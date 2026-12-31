\name{rbart}
\alias{rbart_vi}
\alias{plot.rbart}
\alias{fitted.rbart}
\alias{extract.rbart}
\alias{predict.rbart}
\alias{residuals.rbart}
\alias{print.rbart}
\alias{sigma.rbart}
\alias{nobs.rbart}
\title{Bayesian Additive Regression Trees with Random Effects}
\description{
  \strong{Deprecated.} \code{rbart_vi} and its methods run the implementation from dbarts 0.9-x, kept for one release, and are removed in dbarts 1.1-0. A warning (class \code{dbartsDeprecatedWarning}) says so the first time \code{rbart_vi} is called in a session. Grouped random effects live in the \pkg{stan4bart} package (\code{stan4bart::stan4bart}), whose prior on the group spread differs from the one used here, so a refit there moves the results rather than reproducing them.

  Fits a varying intercept/random effect BART model. A fallback this function makes (running single-threaded, disabling verbose output for several threads, recycling \code{group.by}, drawing effects for unseen levels, a failed rejection sample) warns with class \code{dbartsFallbackWarning}, and the deprecated \code{value} argument and \code{type = "post-mean"} of \code{predict} warn with class \code{dbartsDeprecatedWarning}.
}
\usage{
rbart_vi(
    formula, data, test, subset, weights, offset, offset.test = offset,
    group.by, group.by.test, prior = cauchy,
    sigest = NA_real_, sigdf = 3.0, sigquant = 0.90,
    k = 2.0,
    power = 2.0, base = 0.95,
    n.trees = 75L,
    n.samples = 1500L, n.burn = 1500L,
    n.chains = 4L, n.threads = defaultNumThreads(n.chains),
    combineChains = FALSE,
    n.cuts = 100L, useQuantiles = FALSE,
    n.thin = 5L, keepTrainingFits = TRUE,
    printEvery = 100L, printCutoffs = 0L,
    verbose = TRUE,
    keepTrees = TRUE, keepCall = TRUE,
    seed = NA_integer_,
    keepSampler = keepTrees,
    keepTestFits = TRUE,
    callback = NULL,
    \dots)

\S3method{plot}{rbart}(
    x, plquants = c(0.05, 0.95), cols = c('blue', 'black'), \dots)

\S3method{fitted}{rbart}(
    object,
    type = c("ev", "ppd", "bart", "ranef"),
    sample = c("train", "test"),
    \dots)

\S3method{extract}{rbart}(
    object,
    type = c("ev", "ppd", "bart", "ranef", "trees"),
    sample = c("train", "test"),
    combineChains = TRUE,
    \dots)

\S3method{predict}{rbart}(
    object, newdata, group.by, offset,
    type = c("ev", "ppd", "bart", "ranef"),
    combineChains = TRUE,
    weights = NULL,
    na.action = dbarts::na.keepPredictors,
    \dots)

\S3method{residuals}{rbart}(object, \dots)

\S3method{print}{rbart}(x, \dots)

\S3method{sigma}{rbart}(object, \dots)

\S3method{nobs}{rbart}(object, \dots)
}
\arguments{
  \item{group.by}{
    Grouping factor. Can be an integer vector/factor, or a reference to such in \code{data}. In \code{predict}, a character or numeric vector names its groups by value, as a factor of it does. With a data object in place of a formula and data, \code{group.by} is looked up where the call was written; with a formula and data it is looked up in \code{data} first (as \code{lm}'s \code{weights}).
  }
  \item{group.by.test}{
    Grouping factor for test data, of the same type as \code{group.by}. Can be missing.
  }
  \item{prior}{
    A function or symbolic reference to built-in priors. A built-in is named by symbol or string (\code{cauchy}, \code{"gamma"}); any other name refers to the caller's function, and an unknown string is refused. Determines the prior over the standard deviation of the random effects. Supplied functions take two arguments, \code{x} - the standard deviation, and \code{rel.scale} - the standard deviation of the response variable before random effects are fit. Built in priors are \code{cauchy} with a scale of 2.5 times the relative scale and \code{gamma} with a shape of 2.5 and scale of 2.5 times the relative scale.
  }
  \item{n.thin}{
    The number of tree jumps taken for every stored sample, but also the number of samples from the posterior of the standard deviation of the random effects before one is kept.
  }
  \item{keepTestFits}{
    Logical where, if false, test fits are obtained while running but not returned. Useful with \code{callback}.
  }
  \item{callback}{
    Optional function of \code{trainFits}, \code{testFits}, \code{ranef}, \code{sigma}, and \code{tau}. Called after every post-burn-in iteration and the results of which are collected and stored in the final object. With \code{test = \link{at}(...)}, \code{testFits} is a matrix with a row for each row changed and a column for each setting.
  }
  \item{formula, data, test, subset, weights, offset, offset.test, sigest, sigdf, sigquant, k, power, base, n.trees, n.samples, n.burn, n.chains, n.threads, combineChains, n.cuts, useQuantiles, keepTrainingFits, printEvery, printCutoffs, verbose, keepTrees, keepCall, seed, keepSampler, \dots}{
    Same as in \code{\link{bart}}, except \code{sigdf} and \code{sigquant}, which \code{bart} no longer takes and which are as in \code{\link{bartBT}}. \code{n.threads} defaults to the number of cores that \code{\link{guessNumCores}} finds, or to \code{n.chains} if that is smaller. \code{k} is applied only when supplied; otherwise the defaults are those of \code{\link{dbarts}}. A \code{sigest} that is not a number is estimated once for each chain and once more beforehand, announced under \code{verbose} the one time, on one thread. A supplied \code{seed} is used for this call only: the caller's random number stream is left as it was found. Unlike \code{bart}, the thread count changes the draws: with more than one thread the chains run in worker processes, each seeded from \code{seed} or, without one, from R's random number stream, so \code{set.seed} reproduces a run at the same \code{n.threads}, while one thread runs the chains in turn on R's stream. \code{weights} are precisions, so a row's residual variance is \eqn{\sigma^2 / w_i}{sigma^2 / w_i}, and a binary response takes only weights of 0 and 1; other weights are refused. A continuous fit's \code{"ppd"} draws read the weights as \code{\link{bart}}'s do: a training row at the fit's weight (\code{NA} at 0), a test row at its \code{test} weight, and, in \code{predict}, a row of \code{newdata} at the \code{weights} column of its data where \code{newdata} holds it, or at \code{weights} where \code{predict} is given them, one value or one per row of \code{newdata}; rows with none are drawn at weight 1 under a warning. A binary fit's weights only mark rows in (1) or out (0), so its draws are \code{NA} at a row of weight 0 by every route, unlike a binary \code{\link{bart}} fit, whose \code{predict} reads \code{weights} as trials and draws a zero count there, and \code{predict} warns that a \code{weights} it is given are not otherwise used. Missing \code{weights} are refused. A \code{dbartsData} object carrying \code{bases}, the data of a sampler of several forests, fits one forest here, the bases left out, as \code{\link{dbarts}} does given no \code{forests}.
  }
  \item{object}{
    A fitted \code{rbart} model.
  }
  \item{newdata}{
    Same as \code{test}, but named to match \code{\link{predict}} generic. With \code{\link{at}}, as \code{test} or \code{newdata}, a row keeps its group unless the variable that \code{group.by} names is changed.
  }
  \item{na.action}{
    What \code{predict} does with the rows of \code{newdata} that have a missing value, or whose \code{offset}, \code{weights} or \code{group.by} has one; see \sQuote{At Prediction} in \code{\link{na.keepPredictors}}. The fit itself drops rows with missing values, so by default they are refused; \code{na.pass} gives \code{NA} for them.
  }
  \item{type}{
    One of \code{"ev"}, \code{"ppd"}, \code{"bart"}, \code{"ranef"}, or \code{"trees"} for the posterior of the expected value, posterior predictive distribution, non-parametric/BART component, random effect, or saved trees respectively. The expected value is the sum of the BART component and the random effects, while the posterior predictive distribution is a response sampled with that mean. To synergize with \code{\link[stats]{predict.glm}}, \code{"response"} can be used as a synonym for \code{"ev"} and \code{"link"} can be used as a synonym for \code{"bart"}. For additional details on tree extraction, see the corresponding subsection in \code{\link{bartBT}}.
  }
  \item{sample}{
    One of \code{"train"} or \code{"test"}, referring to the training or tests samples respectively.
  }
  \item{x, plquants, cols}{
    Same as in \code{\link{plot.bart}}.
  }
}
\details{
  A fit in which every predictor holds one value on the rows kept, those of weight 0 left out, with no forest having a basis, is refused, naming the columns, as by \code{\link{bart}}.

  Fits a BART model with additive random intercepts, one for each factor level of \code{group.by}. For continuous responses:

\itemize{
  \item \eqn{y_i \sim N(f(x_i) + \alpha_{g[i]}, \sigma^2)}{y_i ~ N(f(x_i) + \alpha_{g[i]}, \sigma^2)}
  \item \eqn{\alpha_j \sim N(0, \tau^2)}{\alpha_j ~ N(0, \tau^2)}.
}

For binary outcomes the response model is changed to \eqn{P(Y_i = 1) = \Phi(f(x_i) + \alpha_{g[i]})}{P(Y_i = 1) = Phi(f(x_i) + alpha_{g[i]})}. \eqn{i} indexes observations, \eqn{g[i]} is the group index of observation \eqn{i}, \eqn{f(x)} and \eqn{\sigma_y}{sigma_y} come from a BART model, and \eqn{\alpha_j}{alpha_j} are the independent and identically distributed random intercepts. Draws from the posterior of \eqn{tau} are made using a slice sampler, with a width dynamically determined by assessing the curvature of the posterior distribution at its mode.

\subsection{Out Of Sample Groups}{
  Predicting random effects for groups not in the training sample is supported by sampling from their posterior predictive distribution, that is a draw is taken from \eqn{p(\alpha \mid y) = \int p(\alpha \mid \tau)p(\tau \mid y)d\alpha}{p(alpha | y) = integral p(alpha | tau)p(tau | y)d alpha}. For out-of-sample groups in the test data, these random effect draws can be kept with the saved object. For those supplied to \code{predict}, they cannot and may change for subsequent calls.
}

\subsection{Data}{
  Data are handled as in dbarts 0.9-x and not as \code{\link{bart}} does: a factor predictor is expanded to indicator columns, rows with missing values are dropped (\code{na.omit}), and the response must be continuous or binary.
}

\subsection{Generics}{
  See the generics section of \code{\link{bartBT}}. \code{sigma(fit)} is the posterior mean of the residual standard deviation, \code{mean(fit$sigma)}, and 1 on a binary response, which has none; \code{nobs(fit)} counts the rows in the likelihood, those of positive weight. \code{fitted}, \code{residuals}, \code{extract}, \code{sigma} and \code{nobs} warn of an argument name they do not take, and then disregard it.
}
}
\value{
  An object of class \code{rbart}. Contains all of the same elements of an object of class \code{\link{bart}}, as well as the elements:

  \item{ranef}{
    Samples from the posterior of the random effects. A array/matrix of posterior samples. The \eqn{(k, l, j)} value is the \eqn{l}th draw of the posterior of the random effect for group \eqn{j} (i.e. \eqn{\alpha^*_j}{\alpha*_j}) corresponding to chain \eqn{k}. When \code{n.chains} is one or \code{combineChains} is \code{TRUE}, the result is a collapsed down to a matrix.
  }
  \item{ranef.mean}{
    Posterior mean of random effects, derived by taking mean across group index of samples.
  }
  \item{tau}{
    Matrix of posterior samples of \code{tau}, the standard deviation of the random effects. Dimensions are equal to the number of chains times the numbers of samples unless \code{n.chains} is one or \code{combineChains} is \code{TRUE}.
  }
  \item{\code{first.tau}}{
    Burn-in draws of \code{tau}.
  }
  \item{\code{callback}}{
    Optional results of \code{callback} function.
  }
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}
}
\seealso{
  \code{\link{bart}}, \code{\link{dbarts}}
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

n.g <- 10
g <- sample(n.g, length(y), replace = TRUE)
sigma.b <- 1.5
b <- rnorm(n.g, 0, sigma.b)

y <- y + b[g]

df <- as.data.frame(x)
colnames(df) <- paste0("x_", seq_len(ncol(x)))
df$y <- y
df$g <- g

## low numbers to reduce run time
rbartFit <- suppressWarnings(
    rbart_vi(y ~ . - g, df, group.by = g,
             n.samples = 40L, n.burn = 10L, n.thin = 2L,
             n.chains = 1L,
             n.trees = 25L, n.threads = 1L))
}
\keyword{nonparametric}
\keyword{tree}
\keyword{regression}
\keyword{randomeffects}

