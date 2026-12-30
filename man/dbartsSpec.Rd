\name{dbartsSpec}
\alias{dbartsSpec}
\title{Discrete Bayesian Additive Regression Trees Sampler Specification}
\description{
  Resolves the \code{control}/\code{model}/\code{data} triple and family token that describe a sampler, without constructing one. Intended for packages that embed dbarts - in particular \code{LinkingTo: dbarts} packages that build a sampler in R from the returned pieces and hold its handle for the C API in \file{dbarts.h} - and that supply their own design matrix.
}
\usage{
dbartsSpec(
    data, control = dbarts::dbartsControl(),
    power = 2, base = 0.95, split.probs = NULL, leaf.prior = normal,
    proposal.probs = c(
        birth_death = 0.6, swap = 0, change = 0.4, perturb = 0,
        rule_gibbs = 0, birth = 0.5),
    monotone = NULL, interactions = NULL, blocks = NULL,
    variance = NULL,
    forests = NULL, n.trees = NULL,
    sigest = NULL, seed = NULL,
    family = c("auto", "gaussian", "student", "probit", "logistic", "aft",
               "multinomial", "ordinal", "nbinom"),
    weights.type = NULL,
    survival = NULL, active = NULL, tree.prior = NULL,
    parentEnv = parent.frame(), \dots)
}
\arguments{
  \item{data}{
    A \code{dbartsData} object, as built by \code{\link{dbartsData}}. Unlike \code{\link{dbarts}}, this function does no response ingestion of its own: the response must already be materialized. A data object carrying an \eqn{n \times K}{n x K} \code{counts} matrix resolves to \code{family = "multinomial"} even from \code{"auto"} - the slot IS the declaration - and is refused under any other family. Where \code{family = "auto"} resolves, the family is reported in a one-line message when \code{control} was built with \code{verbose = TRUE}; this function has no \code{verbose} argument of its own.
  }
  \item{control, power, base, split.probs, tree.prior, leaf.prior, proposal.probs, monotone, interactions, blocks, variance, forests, n.trees, sigest, seed, family, weights.type, \dots}{
    As in \code{\link{dbarts}} (except that \code{proposal.probs}, the control's setting, is still accepted here as it is at \code{\link{dbarts}}: it is used, with a deprecation warning, is refused beside a \code{control} whose own call named it, and does not reach a forest that states its own), including the frozen \code{proposal.probs} mixture - all five structural probabilities zero, which proposes no structure and draws only the leaf values, \code{sigma} and the family's latents. The prior arguments are evaluated in dbarts's own prior vocabulary, so bare expressions such as \code{normal(k = chi(1.25, Inf))} resolve regardless of what the caller has attached; so do the forest constructors inside \code{monotone}, \code{interactions}, \code{blocks}, \code{variance} and \code{forests}, evaluated in \code{parentEnv} (see \code{\link{dbartsForests}}). The residual prior rides \code{family} here as everywhere (\code{family = gaussian(sigma = chisq(df, quant))}); the 0.9-x spellings \code{resid.prior}, \code{sigma} and \code{node.prior} were never arguments of this function and are refused by name, naming \code{family = gaussian(sigma = )}, \code{sigest} and \code{leaf.prior} respectively. A \code{\link{forest}}'s \code{basis} is read against \code{data} as \code{\link{dbarts}} reads one beside a data object: a name is read from the frame the object keeps, or from the columns it holds, its predictors and response and a sampler's bases by the text each was written as, and otherwise where \code{forest()} was called; a value has one entry for each row the object was handed, before its \code{subset} and \code{na.action}, and is cut with them. The list states the forests in full: what the data object held is replaced, a forest keeping a held basis by writing it as it was written, with its recorded scale, and no list, or a list of one forest with no basis, gives one forest. \code{family}'s eight-token vocabulary is narrower than \code{\link{dbarts}}'s by design - multinomial's K-forest engine and \code{hurdle.lognormal}'s two-sampler composition build through \code{\link{bart}}, never through this construct-only bypass; the wider set lives there.
  }
  \item{survival}{
    For \code{family = "aft"} only: a vector of per-observation status codes, 1 for an observed event and 0 for a right-censored observation, with the response holding log event/censoring times. \code{\link{dbarts}} reads this off a \code{Surv} or two-column response; a caller supplying log-times directly supplies it here. \code{NULL} for every other family.
  }
  \item{active}{
    Rows to switch off from the start: 0 or 1 for each row of \code{data}, 0 switching the row off, with the meaning and checks of the sampler's \code{setActiveRows}. A row that is off stays in the data but not in the likelihood. The starting sigma is estimated from the rows that are on, and a sampler built from the list reads its other starting values from those rows too (\code{\link{dbartsSampler-class}}). \code{NULL} keeps the mask \code{data} already carry, as a sampler's data do. A vector replaces that mask, and all ones switches every row on. A number given as \code{sigest} is used as it is. Where the rows that are on hold fewer than two distinct values of the response, a gaussian, Student-t, aft or negative binomial fit uses every row instead, with a warning. Where a \code{linear} leaf, or a forest on a numeric column that states no \code{sd}, also has to use every row, \code{new("dbartsSampler", ...)} warns again for those numbers.
  }
  \item{parentEnv}{
    The environment in which the prior and forest constructor arguments are evaluated; defaults to the caller's frame, which is almost always what is wanted. Pass explicitly when forwarding arguments from another function.
  }
}
\details{
  \code{\link{dbarts}} does two separable things: it ingests a formula or a pair of matrices into a \code{dbartsData}, and it then resolves that data into a full sampler specification - choosing the response family, coding the response, applying the family's weight policy, estimating a starting \code{sigma}, parsing the priors, and recording on the model and data the monotonicity, interaction and block constraints, the forests and a variance forest, the residual degrees of freedom, and the survival status. \code{\link{dbartsData}} exposes the first half. This function exposes the second, and returns the pieces rather than a sampler.

  Both entry points call the same resolution on the \code{dbartsData} they end up with, so a sampler built from this function's output draws the same samples as the equivalent \code{\link{dbarts}} call given the SAME data object. The two can still resolve a given family differently, because \code{\link{dbarts}} performs its own response ingestion first - coding a factor response into a count matrix, for instance - while this function does none: a call this function refuses for the raw response \code{\link{dbarts}} can still accept, by ingesting it into the shape this function requires.

  \subsection{Use with the C API}{
    The \code{family} element of the returned list names the family the sampler is built with, and the \code{dbarts_family} value \code{dbarts_sampler_getInfo} reports for it (\code{"gaussian"} names \code{DBARTS_FAMILY_GAUSSIAN}, and so on). \code{"auto"} asks this function to dispatch on the shape of the response, which is correct for \code{"gaussian"}, \code{"probit"}, and \code{"ordinal"} - each is inferable from the response coding or from an attribute - but is \emph{wrong} for \code{"aft"} and \code{"logistic"}, which are indistinguishable by shape from \code{"gaussian"} and \code{"probit"} respectively, and for \code{"nbinom"}, which is never inferred (a count vector resolves to \code{"gaussian"}). Name the family and the question does not arise.
  }
  \subsection{Differences from dbarts()}{
    \code{sigest} defaults to \code{NULL}, which like \code{"auto"} estimates the starting sigma from the data's response, as \code{\link{dbarts}} does: a starting estimate or response scale a sampler wrote into the data object is not read, since a new fit is a new model (use the sampler's \code{copy()} for the same model again). A number states it, and \code{"dense"} or \code{"sparse"} names the routine. An explicit \code{NA} for \code{sigest} is a missing value and is refused. Cut points are taken from \code{control} only when the data does not already carry resolved per-column counts.

    Families that require ingestion this function does not perform are unavailable: \code{"hazard"} needs person-period expansion, and \code{"hurdle.lognormal"} describes more than one sampler. \code{"multinomial"} is in this function's own vocabulary, but only for a \code{data} object whose response is already an \eqn{n \times K}{n x K} \code{counts} matrix (see \code{data} above, and \code{\link{dbartsData}}'s \code{counts} argument); given a factor-coded or plain numeric response instead, it is refused with a message naming the counts route, even though \code{\link{dbarts}} accepts the same factor by coding it into that shape first.
  }
}
\value{
  A list with components
  \item{control}{a \code{dbartsControl}, holding the run settings; its \code{n.trees}, \code{useQuantiles} and \code{binary} are copies of the model's and the data's, which a sampler built from the list writes on it.}
  \item{model}{a \code{dbartsModel}, carrying the parsed priors, each forest's record and the variance forest's, the category count, the shape setting, the hazard periods, the resolved \code{weights.type} (never \code{NA}), and any monotone, interaction, block, and residual-degrees-of-freedom attributes.}
  \item{data}{a \code{dbartsData}, with the response coded, \code{sigma} resolved, and the censoring status and quantile rule recorded. Its weights slot holds the fit's weights, a \code{"probit"}, \code{"ordinal"} or \code{"nbinom"} fit's 0/1 weights among them, as given, so \code{new("dbartsSampler", spec$control, spec$model, spec$data)} makes the sampler \code{dbarts} makes: the response's scale, a count fit's center, a \code{linear} leaf's covariate centers and scales and a numeric forest's default \code{sd} are read over the rows the weights keep, and the two are \code{identical()} in the stored state and every array \code{run()} returns from the same seed. A mask given as \code{active} is carried on the data and composes with the weights, a row being in when its weight is positive and the mask keeps it. In a binary fit the response of a row that is out is taken as 0 where it is neither 0 nor 1; give the row its response with \code{$setResponse} before a sampler made from the list takes it in. Where the rows the weights and the mask keep hold fewer than two distinct values of the response in a gaussian, Student-t, aft or negative binomial fit, and a \code{linear} leaf or a forest on a numeric column that states no \code{sd} takes numbers from those rows too, that route warns twice, here for the response's scale and center and at creation for those and the leaf's or the column's numbers, where \code{dbarts} warns once.}
  \item{family}{the resolved family token, never \code{"auto"}.}
}
\seealso{
  \code{\link{dbarts}}, \code{\link{dbartsData}}, \code{\link{dbartsControl}}, \code{\link{dbartsPriors}}
}
\examples{
f <- function(x) {
    10 * sin(pi * x[,1] * x[,2]) + 20 * (x[,3] - 0.5)^2 +
      10 * x[,4] + 5 * x[,5]
}

set.seed(99)
sigma <- 1.0
n     <- 100

x  <- matrix(runif(n * 10), n, 10)
Ey <- f(x)
y  <- rnorm(n, Ey, sigma)

data <- dbartsData(x, y)
control <- dbartsControl(n.chains = 1L, n.samples = 20L, n.burn = 10L, updateState = FALSE)

## an ordinary specification, then the sampler it describes
spec <- dbartsSpec(data, control = control, n.trees = 25L)
spec$family

sampler <- new("dbartsSampler", spec$control, spec$model, spec$data)
samples <- sampler$run()

## additive-only fit, monotone in the fourth predictor
constrained <- dbartsSpec(data, control = control,
                          interactions = interactions(max.order = 1L),
                          monotone = c(rep(0, 3), 1, rep(0, 6)), n.trees = 25L)
constrained$model@interaction.max.order
}
