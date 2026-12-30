\name{dbarts-package}
\alias{dbarts-package}
\docType{package}
\title{Discrete Bayesian Additive Regression Trees Sampler}
\description{
  Fits Bayesian additive regression trees (BART; Chipman, George, and McCulloch 2010), a Bayesian \dQuote{sum-of-trees} model in which each tree is held to be a weak learner by its prior. The package offers two ways in, described below, and provides a \pkg{BayesTree}-compatible interface.

  What distinguishes \pkg{dbarts} from other BART implementations is that its sampler is \emph{mutable}: predictors, response, offset, and weights can be swapped \emph{between} MCMC draws, so that BART can be a conditional model inside a larger Gibbs or Metropolis-Hastings sampler rather than only a standalone fit.
}
\section{Fitting a model}{
  For an ordinary fit, use one of the fitting functions. Each runs the sampler to completion and returns posterior draws.

  \itemize{
    \item \code{\link{bart}} - the current interface, taking a formula or matrices and reaching the full feature set, including every response \code{family}. This is the one to reach for first.
    \item \code{\link{bartBT}} - the \pkg{BayesTree}-compatible interface, kept at its historical defaults (200 trees, one chain, BayesTree's tree-move mixture, factors expanded to indicator columns, binary responses probit, rows with missing values dropped).
    \item \code{\link{xbart}} - crossvalidates over \code{k}, \code{power}, \code{base}, and the tree count.
    \item \code{\link{pdbart}} - partial dependence plots for one or two variables.
  }

  Fits support \code{\link[=predict.bart]{predict}}, \code{\link[=fitted.bart]{fitted}}, \code{\link[=residuals.bart]{residuals}}, \code{\link{extract}}, \code{\link[=plot.bart]{plot}}, and \code{\link[=summary.bart]{summary}}; see \code{\link{bartBT}}'s \sQuote{Generics} section for what each returns and on which scale. \code{type = "survival"} gives survival-curve draws from a survival fit.
}
\section{Driving the sampler directly}{
  \code{\link{dbarts}} builds a \code{\link[=dbartsSampler-class]{dbartsSampler}} without running it. The sampler is a \link[=ReferenceClasses]{reference class} whose methods - \code{run}, \code{setResponse}, \code{setPredictor}, \code{setOffset}, \code{setWeights}, and the rest - map onto the underlying C++ engine, so an outer sampler can alternate its own draws with BART's. \code{\link{dbartsData}} and \code{\link{dbartsControl}} build its data and control objects, \code{\link{dbartsPriors}} its priors, and the sampler's \code{\link{samplePriorPredictive}} method draws from the prior for calibration before any fitting. \code{\link{dbartsSpec}} resolves the same specification without constructing a sampler, for packages that embed dbarts and supply their own design matrix.
}
\section{Model features}{
  Reached through \code{\link{bart}} and \code{\link{dbarts}} unless noted.

  \itemize{
    \item Response families (\code{family}): \code{"gaussian"}, \code{"probit"}, \code{"logistic"}, accelerated failure time (\code{"aft"}), discrete-time survival hazard (\code{"hazard"}, \code{"hazard.logistic"}), multinomial (\code{"multinomial"}), ordered categorical (\code{"ordinal"}), negative-binomial counts (\code{"nbinom"}), and semicontinuous two-part (\code{"hurdle.lognormal"}, \code{bart} only). \code{"auto"}, the default, resolves the family from the response.
    \item Outlier-robust Student-t errors (\code{family = student(...)}) and a heteroscedastic variance forest (\code{variance}).
    \item Structural constraints: monotonicity (\code{monotone}), interaction limits (\code{\link{interactions}}), and block-additivity (\code{\link{blocks}}).
    \item Leaf models: constant or linear (\code{leaf.prior}; see \code{\link{dbartsPriors}}).
    \item Variable selection by the DART prior (\code{split.probs = dart()}).
    \item Predictors: missing values incorporated in place unconditionally, unordered factors split on level subsets (\code{factors}), and sparse or mixed dense/sparse input (\code{Matrix::dgCMatrix}, \code{\link{sparseFactor}}).
    \item Warm starts from a previous fit (\code{warm.start}) or by XBART-style grow-from-root (\code{n.grow.sweeps}).
  }
}
\section{Reproducibility}{
  Every chain runs its own random number generator, so results never depend on the thread count and sampling does not advance R's stream. Calling \code{\link{set.seed}} beforehand suffices; passing \code{seed} instead makes a fit reproducible without touching R's stream at all. See \code{\link{bart}}'s \sQuote{Reproducibility} section.
}
\section{Memory}{
  The sampler itself holds the leaf each observation is in, 1 byte per observation per tree per chain, and about 32 bytes per observation per chain beside it. Each tree of a variance forest takes 12 bytes per observation per chain. A test set adds 1 byte per test row per tree per chain, from the first run that records its fits on. An entry of these leaf arrays takes 4 bytes in place of 1 once a tree has more than about 125 leaves, which can happen when a few trees are fitted to many rows. The predictor store costs 2 bytes per cell once, whatever the chain count, because every chain reads the same store. A test set also costs its own store, 2 bytes per test cell, and 8 bytes per test row per chain.

  Worked examples, for the sampler alone (the engine and its predictor store, not the returned draws):

  \tabular{lllll}{
    \bold{observations} \tab \bold{predictors} \tab \bold{trees} \tab \bold{chains} \tab \bold{sampler} \cr
    10,000    \tab 10 \tab  75 \tab 1 \tab 1.5 MB   \cr
    100,000   \tab 20 \tab 200 \tab 1 \tab 30 MB    \cr
    100,000   \tab 20 \tab 200 \tab 4 \tab 100 MB   \cr
    1,000,000 \tab 50 \tab 200 \tab 1 \tab 360 MB
  }

  A large-\eqn{n}{n} fit is usually limited not by the sampler but by the training predictions it returns. \code{yhat.train} is 8 bytes per observation per draw per chain, held once, so the 100,000-observation four-chain fit above at the default 500 draws holds 1.6 GB of returned array against 100 MB of sampler. The lever is \code{keepTrainingFits = FALSE} - an argument of \code{\link{bart}} and of \code{\link{dbartsControl}}, and \code{keeptrainfits} on \code{\link{bartBT}} - which drops the array, the fitted means taken from it and, in a model of several forests, each forest's fits; \code{\link[=predict.bart]{predict}} on a \code{keepTrees} fit recovers them for whichever rows are wanted, at 8 bytes per row per draw per chain, held once. \code{yhat.test} is likewise 8 bytes per test row per draw per chain, and \code{keepFits = FALSE} drops it along with \code{yhat.train}. In a model of several forests, each forest's own fits, \code{forestFits} and \code{forestFits.test}, take as much again for each forest, and \code{keepForestFits = FALSE} drops them alone:

  \tabular{ll}{
    \strong{kept for each draw}      \tab \strong{dropped by \code{FALSE} for any of} \cr
    \code{yhat.train}      \tab \code{keepFits}, \code{keepTrainingFits} \cr
    \code{forestFits}      \tab \code{keepFits}, \code{keepTrainingFits}, \code{keepForestFits} \cr
    \code{yhat.test}       \tab \code{keepFits} \cr
    \code{forestFits.test} \tab \code{keepFits}, \code{keepForestFits}
  }

  A per-draw \code{callback} (see \code{\link{bart}}) goes further alongside \code{keepFits = FALSE} by never allocating the array at all, taking the 100,000-observation four-chain fit above from about 1770 MB to about 124 MB, and a 1,000,000-observation one-chain fit at 50 predictors from about 4900 MB to about 780 MB.

  Two options cost more than their names suggest. \code{keepTrees} keeps every draw's trees, about 24 bytes per node per tree per draw per chain, which is 23 MB per chain at 200 trees and 500 draws and grows with the tree count and the draw count but not with \eqn{n}{n}. A designated-covariate leaf (\code{leaf.prior = linear(...)}) also holds each observation's fit in each tree, 8 bytes per observation per tree per chain beside the 1 byte above: at 100,000 observations, 200 trees and one chain, 180 MB in place of 20 MB. What it keeps of a leaf from one iteration to the next takes at most 256 MB over all chains.
}
\section{Using dbarts from another package}{
  Calling the R interface needs no special linkage. A package that drives the sampler from C should declare \code{LinkingTo: dbarts} and use the flat C API declared in the installed header \file{dbarts/dbarts.h}, whose entry points are reached through \code{R_GetCCallable} and versioned by the two-component handshake \code{DBARTS_C_API_MAJOR}/\code{DBARTS_C_API_MINOR}, with \code{dbarts_apiHash()} as an opt-in exact-ABI check, which moves on additive releases as well. That header names no R type. The handle its entry points take is made by \code{dbarts_sampler_create}, or is the address in the external pointer of a sampler built in R - \code{\link{dbarts}} or \code{\link{dbartsSpec}} - read with \code{R_ExternalPtrAddr}. See \code{\link{dbarts-embedding}}. The C++ interface of releases before 1.0-0, \file{dbarts/R_C_interface.hpp}, has been removed.
}
\references{
Chipman, H., George, E., and McCulloch, R. (2010)
   BART: Bayesian additive regression trees.
        \emph{The Annals of Applied Statistics}, \bold{4}(1), 266--298.
        \doi{10.1214/09-AOAS285}.
}
\author{
  Vincent Dorie \email{vdorie@gmail.com}, with Hugh Chipman and Robert McCulloch. See \code{citation("dbarts")} for how to cite the package.
}
\seealso{
  \code{\link{bart}} to fit a model, \code{\link{dbarts}} to build a sampler, and the package vignettes: \code{vignette("gibbs_sampler_mixture_model", package = "dbarts")}, \code{vignette("working_with_saved_trees", package = "dbarts")} and \code{vignette("dbarts-as-a-component", package = "dbarts")}.
}
\keyword{package}
\keyword{nonparametric}
\keyword{tree}
\keyword{regression}
