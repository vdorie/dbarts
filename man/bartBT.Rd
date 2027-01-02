\name{bartBT}
\alias{bartBT}
\alias{plot.bart}
\alias{print.bart}
\alias{extract}
\alias{predict.bart}
\alias{extract.bart}
\alias{fitted.bart}
\alias{residuals.bart}
\alias{family.bart}
\title{Bayesian Additive Regression Trees}
\description{
BART is a Bayesian \dQuote{sum-of-trees} model in which each tree is constrained by a prior to be a weak learner.

\itemize{
  \item For numeric response \eqn{y = f(x) + \epsilon}{y = f(x) + \epsilon}, where \eqn{\epsilon \sim N(0, \sigma^2)}{\epsilon ~ N(0, \sigma^2)}.
  \item For binary response \eqn{y}, \eqn{P(Y = 1 \mid x) = \Phi(f(x))}{P(Y = 1 | x) = \Phi(f(x))}, where \eqn{\Phi}{Phi} denotes the standard normal cdf (probit link).
  \item \code{bartBT} is the BayesTree-compatible surface: 0.9-34's argument list exactly, no new features, and no \code{family} argument at all - every fit is the default gaussian/probit pair above. \code{\link{bart}} reaches every other response family - logistic, accelerated failure time, discrete-time survival hazard, K-category multinomial, ordered categorical, negative-binomial counts, and semicontinuous two-part responses - plus its own formula-term multi-forest interface.
}
}
\usage{
bartBT(
    x.train, y.train, x.test = matrix(0.0, 0, 0),
    sigest = NA, sigdf = 3, sigquant = 0.90,
    k = 2.0,
    power = 2.0, base = 0.95, splitprobs = 1 / numvars,
    binaryOffset = 0.0, weights = NULL,
    ntree = 200,
    ndpost = 1000, nskip = 100,
    printevery = 100, keepevery = 1, keeptrainfits = TRUE,
    usequants = FALSE, numcut = 100, printcutoffs = 0,
    verbose = TRUE, nchain = 1, nthread = 1, combinechains = TRUE,
    keeptrees = FALSE, keepcall = TRUE, sampleronly = FALSE,
    seed = NULL,
    proposalprobs = NULL,
    keepsampler = keeptrees)

\method{plot}{bart}(
    x,
    plquants = c(0.05, 0.95), cols = c('blue', 'black'),
    \dots)

\method{predict}{bart}(
    object, newdata,
    type = c("ev", "ppd", "bart", "forest", "sigma", "survival"),
    offset = NULL, weights = NULL,
    combineChains = TRUE,
    ci.level = NULL,
    forest = NULL,
    bases = NULL,
    na.action = dbarts::na.keepPredictors,
    times = NULL,
    n.threads,
    \dots)

\method{print}{bart}(x, \dots)

extract(object, \dots)
\method{extract}{bart}(
    object,
    type = c("ev", "ppd", "bart", "loglik", "trees", "forest",
             "sigma", "k", "leaf.prior.sd", "varcount", "survival"),
    sample = c("train", "test"),
    combineChains = TRUE,
    forest = NULL,
    contribution = FALSE,
    times = NULL, \dots)

\method{fitted}{bart}(
    object,
    type = c("ev", "ppd", "bart", "forest"),
    sample = c("train", "test"),
    ci.level = NULL,
    \dots)

\method{residuals}{bart}(object, type = "ev", \dots)

\method{family}{bart}(object, \dots)
}
\arguments{
   \item{x.train}{
     Explanatory variables for training (in sample) data. May be a matrix or a data frame, with rows corresponding to observations and columns to variables. If a variable is a factor in a data frame, it is replaced with dummies. Note that \eqn{q} dummies are created if \eqn{q > 2} and one dummy is created if \eqn{q = 2}, where \eqn{q} is the number of levels of the factor. A sparse \code{Matrix::dgCMatrix} of ordinal predictors is also accepted, as is a data frame mixing ordinary columns with \code{Matrix::sparseVector} or \code{dgCMatrix} columns; see \code{\link{dbarts}}.
   }
   \item{y.train}{
     Dependent variable for training (in sample) data. If \code{y.train} is numeric a continuous response model is fit (normal errors). If \code{y.train} is a two-level factor (or logical, or two-level character) or has only values 0 and 1, then a binary response model with a probit link is fit. A factor with three or more levels is an error, whose message names both remedies: \code{\link{bart}(x, y, family = "multinomial")} for a multinomial fit, or \code{as.integer(y) - 1L} to keep the numbers dbarts 0.9-x fit from the level codes.
   }
   \item{x.test}{
     Explanatory variables for test (out of sample) data. Should have same column structure as \code{x.train}. A data frame is read by column name, as in \code{predict}, and columns \code{x.train} lacks are left out; a matrix must have as many columns as \code{x.train}. \code{bartBT} will generate draws of \eqn{f(x)} for each \eqn{x} which is a row of \code{x.test}. \code{\link{at}} is not taken here; \code{\link{bart}} and \code{predict} take it.
   }
   \item{sigest}{
     For continuous response models, an estimate of the residual standard deviation (residual standard error), \eqn{\sigma}{sigma}, used to calibrate an inverse-chi-squared prior on the error variance. A positive number, or one of \code{"auto"}, \code{"dense"} and \code{"sparse"}, naming how one is made: each gives the residual standard deviation of the linear regression of the response on the predictors, factors entering as indicator columns whatever the trees are given, and, where that regression leaves no residual degrees of freedom, the standard deviation of the response, less its offset where one is given, over the observations of positive weight, weighted as the regression is (\code{summary(lm(y ~ 1, weights = weights))$sigma}, \code{sd(y)} at unit weights), which a line under \code{verbose} and one in the fit's \code{summary} say, with no warning. (Where rows are out and the observations of positive weight hold fewer than two distinct values of the response, the regression is made on every row instead, under the warning of class \code{dbartsScaleFallbackWarning}.) \code{"auto"} is \code{lm}'s own routine (\code{"dense"}) for a matrix or a data frame and an exact sparse one (\code{"sparse"}) where the caller supplied a sparse-stored column. \code{NA} (the default) is \code{"auto"}; the lines under \code{verbose} are printed with the rest of this function's output. \code{\link{dbarts}} says what the two routines cost, where they differ, and what to pass in place of an expensive estimate, which cannot be interrupted once begun. See \code{sigquant} for more information. Not applicable when \eqn{y} is binary. Same concept as \code{sigest} in \code{\link{dbarts}} and \code{\link{xbart}}.
   }
   \item{sigdf}{
     Degrees of freedom for error variance prior. Not applicable when \eqn{y} is binary. Default 3, Chipman, George, and McCulloch's calibration (see References); an aggressive choice rather than a derived one.
   }
   \item{sigquant}{
     The quantile of the error variance prior that the rough estimate (\code{sigest}) is placed at. The closer the quantile is to 1, the more aggressive the fit will be as you are putting more prior weight on error standard deviations (\eqn{\sigma}{sigma}) less than the rough estimate. Not applicable when \eqn{y} is binary. Default 0.90, from the same source as \code{sigdf}.
   }
   \item{k}{
     For numeric \eqn{y}, \code{k} is the number of prior standard deviations \eqn{E(Y|x) = f(x)} is away from \eqn{\pm 0.5}{+/- 0.5}. The response (\code{y.train}) is internally scaled to range from \eqn{-0.5} to \eqn{0.5}. For binary \eqn{y} fit with the default probit link, \code{k} is the number of prior standard deviations \eqn{f(x)} is away from \eqn{\pm 3}{+/- 3}, the probit reference scale; \code{family = "logistic"} widens this to \eqn{\pm \pi \sqrt{3}}{+/- pi*sqrt(3)}, which is three standard deviations of the standard logistic latent variable (\eqn{\pi / \sqrt{3}}{pi/sqrt(3)} each), the same three-sd span probit's \eqn{\pm 3}{+/- 3} covers. In both cases, the bigger \eqn{k} is, the more conservative the fitting will be. The value can be either a fixed number, or a \emph{hyperprior} of the form \code{chi(df = 1.5, scale = 2)} or \code{halfcauchy(scale = 2)}. \code{bartBT}'s own default is the fixed value 2; see \code{\link{bart}}'s \code{k} item for its \code{NULL} default, a \code{chi(1.5, 2)} hyperprior on binary responses. The default of 2 for continuous responses follows Chipman, George, and McCulloch's argument (see References) that with leaf prior standard deviation \eqn{\sigma_\mu = 0.5 / (k \sqrt{m})}{sigma_mu = 0.5 / (k * sqrt(m))} for \eqn{m} trees, \eqn{k} prior standard deviations of \eqn{f(x)} span the whole coded response range regardless of \eqn{m} -- so \eqn{k = 2} places that range at roughly a 95\% prior interval. The range scaling itself is an outlier-sensitive convention shared with BayesTree/bartMachine: extreme \eqn{y} values compress the effective prior on everything else, for which the published workaround is to log-transform or winsorize such values before fitting, or to let \code{k} adapt via the \code{chi} hyperprior. A written \code{NULL} is refused, saying to leave the argument out for its default.
   }
   \item{power}{
     Power parameter for tree prior. Default 2, Chipman, George, and McCulloch's empirical recommendation (see References) for the split-probability decay \eqn{base (1 + depth)^{-power}}{base * (1 + depth)^(-power)}, not derived from a formula. A written \code{NULL} is refused, saying to leave the argument out for its default.
   }
   \item{base}{
     Base parameter for tree prior. Default 0.95, from the same source as \code{power}. A written \code{NULL} is refused, saying to leave the argument out for its default.
   }
   \item{splitprobs}{
     Prior and transition probabilities of variables used to generate splits. Can be missing/empty/\code{NULL} for equiprobability, a numeric vector of length equal to the number variables, or a named numeric vector with only a subset of the variables specified and a \code{.default} named value. Values given for factor variables are replicated for each resulting column in the generated model matrix. The symbol \code{numvars} is rebound before execution to the number of columns in the model matrix.
   }
   \item{binaryOffset}{
     Used for binary \eqn{y}. When present, the model is \eqn{P(Y = 1 \mid x) = \Phi(f(x) + \mathrm{binaryOffset})}{P(Y = 1 | x) = \Phi(f(x) + binaryOffset)}, allowing fits with probabilities shrunk towards values other than \eqn{0.5}. \eqn{\Phi}{Phi} is the link for the default probit family; a \code{family = "logistic"} fit uses \code{plogis} instead, as noted in the value section below. One number, or one value for each row of \code{x.train}; a vector cannot be given with \code{x.test}, whose rows it has no values for and which this function has no argument for: use \code{\link{bart}}, which takes \code{offset} and \code{offset.test}.
   }
   \item{weights}{
      An optional vector of weights to be used in the fitting process. For a gaussian response, BART fits a model with observations \eqn{y \mid x \sim N(f(x), \sigma^2 / w)}{y | x ~ N(f(x), \sigma^2 / w)}, where \eqn{f(x)} is the unknown function. A probit fit (\code{bartBT}, or \code{\link{bart}} with the default binary family) does not support weights, except that weights identically 1 are treated as absent, and weights that are all 0 and 1 name the rows in the data set, a 0 row leaving the likelihood but keeping its leaf occupancy, its latent and its fitted value (the same holds for \code{family = "ordinal"}); a \code{family = "logistic"} fit treats them as observation counts and requires non-negative whole numbers (a sweep's time can grow with the total count), a count of 0 leaving the row out of the likelihood. A training row's \code{"ppd"} draw is one observation like the row, one 0/1 draw on a binary fit whatever its weight; \code{predict}'s \code{weights} on a binary fit are trial counts, drawing \eqn{\mathrm{Binomial}(w, p)}{Binomial(w, p)} successes with \eqn{p} the fitted probability, a 0 drawing none (see \code{\link{bart}}'s \code{weights} item). A row at weight 0 has \code{NA} \code{"ppd"} draws on every family and in every route: a training row (\code{extract}, \code{fitted(type = "ppd")}), a row of the test sample whose test-frame weight is 0, and, on a gaussian or Student-t fit, a row given \code{weights} of 0 to \code{predict}; an \code{aft} fit takes no case weights at fit time, so only \code{predict(weights = )} reaches a weight of 0 on it, with the same result. A weight of 0 holds a row out of the fit, and on a gaussian fit gives it no noise scale, \eqn{\sigma / \sqrt{w}}{sigma / sqrt(w)}, as \code{\link[stats]{simulate}} gives \code{NaN} at a weight-0 row of an \code{lm} fit; no warning is raised, and every other row's draw is as it would be without the row. To draw such a row as a new observation, state its weight: \code{predict(fit, type = "ppd", weights = 1)}.
   }
   \item{ntree}{
     The number of trees in the sum-of-trees formulation; see \sQuote{Number of Trees} in \code{\link{bart}} on choosing it. A data object holding the bases of a sampler of several forests fits one forest here, as \code{\link{dbarts}} does given no \code{forests}. Like every count on this page (\code{nskip}, \code{ndpost}, \code{numcut}, \code{keepevery}, \code{printevery}, \code{nthread}, \code{nchain}, \code{printcutoffs}), a fractional value is refused, naming the argument, rather than silently truncated; see \code{\link{dbartsControl}} for the shared whole-number rule. A written \code{NULL} is refused, saying to leave the argument out for its default.
   }
   \item{ndpost}{
     The number of posterior draws after burn in, \code{ndpost / keepevery} will actually be returned.
   }
   \item{nskip}{
     Number of MCMC iterations to be treated as burn in.
   }
   \item{printevery}{
     As the MCMC runs, a message is printed every \code{printevery} draws.
   }
   \item{keepevery}{
     Every \code{keepevery} draw is kept to be returned to the user. Useful for \dQuote{thinning} samples.
   }
   \item{keeptrainfits}{
     If \code{TRUE} the draws of \eqn{f(x)} for \eqn{x} corresponding to the rows of \code{x.train} are returned.
   }
   \item{usequants}{
     When \code{TRUE}, determine tree decision rules using estimated quantiles derived from the \code{x.train} variables. When \code{FALSE}, splits are determined using values equally spaced across the range of a variable, or, for a variable with fewer distinct values than \code{numcut}, half-way between neighboring values. See details for more information.
   }
   \item{numcut}{
     The maximum number of possible values used in decision rules (see \code{usequants}, details). A single number applies to every column; otherwise a vector of length equal to \code{ncol(x.train)}, or named as \code{\link{bart}}'s \code{n.cuts} reads. Fewer rules may be used if a covariate lacks enough unique values.
   }
   \item{printcutoffs}{
     The number of cutoff rules to printed to screen before the MCMC is run. Given a single integer, the same value will be used for all variables. If 0, nothing is printed.
   }
   \item{verbose}{
     Logical; if \code{FALSE} suppress printing.
   }
   \item{nchain}{
     Integer specifying how many independent tree sets and fits should be calculated. Default 1 for \code{bartBT}, BayesTree's historical single-chain convention; \code{\link{bart}}'s default is 4.
   }
   \item{nthread, n.threads}{
     A positive integer giving a total thread budget, distinct from \code{nchain}: chains run in parallel across it, but tree sampling itself uses at most one thread per chain, so a budget above \code{nchain} buys the sampler's own sweep nothing. The extra threads serve only the fits at the test rows and \code{predict}, and only where these are large (see \code{n.threads} in \code{\link{dbartsControl}}). A stated value above \code{nchain} is taken, with a warning once per session. \code{bartBT}'s default is 1.

     On \code{predict}, \code{n.threads} is a per-call worker count for the saved-tree replay, defaulting to the fit's own: the replay is partitioned by (chain, posterior draw), each partition writing its own rows and nothing being reduced across workers, so the answer is identical bit for bit at every value and only the time taken changes. It is the last positional argument of every \code{predict} method, so a caller that passes arguments by position is unaffected by its presence. A value that is not a single positive number is an error rather than a silent fallback.
   }
   \item{combinechains, combineChains}{
     Logical; if \code{TRUE}, samples from every chain are collapsed into a single matrix/vector of \code{nchain} \eqn{\times}{x} \code{ndpost} rows (see \sQuote{Value} for the row order); if \code{FALSE}, they are kept in arrays of dimensions equal to \code{nchain} \eqn{\times}{x} \code{ndpost} \eqn{\times}{x} number of observations. Default \code{TRUE} across \code{bartBT} and \code{\link{bart}}; the number of chains is tracked regardless on the returned object's \code{n.chains} component (see \sQuote{Value}). On \code{extract} and \code{predict}, \code{FALSE} keeps that leading \code{nchain} margin - length 1 on a one-chain fit - rather than dropping it there; a scalar type (\code{sigma}, \code{k}, a component's \code{shape}) is then a 1 x samples matrix instead of a plain vector. A fit's own STORED \code{combinechains = FALSE} fields keep 0.9-x's one-chain collapse instead, so \code{$yhat.train} and its siblings never gain that margin on their own.
   }
   \item{keeptrees}{
     Logical; must be \code{TRUE} in order to use \code{predict} with the result of a \code{bart} fit. Note that for models with a large number of observations or a large number of trees, keeping the trees can be very memory intensive. The methods read the kept sampler as \code{\link{bart}}'s \code{keepTrees} item describes; running it further is not a supported use of the fit.
   }
   \item{keepcall}{
     Logical; if \code{FALSE}, returned object will have \code{call} set to \code{NULL}, otherwise the call used to instantiate BART.
   }
   \item{seed}{
     Optional integer specifying the desired pRNG \link[=set.seed]{seed}. \code{NULL} (the default) leaves the fit unseeded, and an explicit \code{NA} is a missing value, as in \code{\link{set.seed}}: it reads as \code{NULL} for one release, with a once-per-session warning; a \code{\link{set.seed}} beforehand then suffices for reproducibility. Supplying \code{seed} instead gives reproducible results without touching R's stream. See the Reproducibility section of \link{bart}.
   }
   \item{proposalprobs}{
     Named numeric vector or \code{NULL}, optionally specifying the proposal rules and their probabilities. Elements should be \code{"birth_death"}, \code{"swap"}, \code{"change"}, \code{"perturb"} and \code{"rule_gibbs"} to control tree structure proposals, and \code{"birth"} to give the relative frequency of birth/death in the \code{"birth_death"} step. \code{NULL} (the default), or a vector naming none of \code{"birth_death"}, \code{"swap"} and \code{"change"}, takes BayesTree's mixture for those three, \code{c(birth_death = 0.5, swap = 0.1, change = 0.4)}, as 0.9-x did (\code{birth} defaults to 0.5 either way); any other vector is completed as \code{\link{dbartsControl}} completes one. \code{\link{bart}}'s default differs: \code{c(birth_death = 0.6, swap = 0, change = 0.4, perturb = 0, rule_gibbs = 0, birth = 0.5)}. All five structural probabilities zero is the frozen mixture: no structural proposal is made, the tree structures stand where they are, and only the leaf values, \code{sigma} and the family's latents keep being drawn, which is how a fitted forest is re-sampled as a fixed basis. Under \code{\link{dbartsControl}}'s default \code{treeShift = "auto"} a frozen forest additionally takes the level-shifting Gibbs step each iteration, the leaf values then being the only thing left to move. \code{bartBT} has no \code{treeShift} formal of its own and always runs at this default; \code{\link{bart}} and a \code{\link{dbarts}} sampler's control object can set it to \code{"always"} or \code{"never"} instead, which changes the sampled values without changing the posterior. A \code{"swap"} element exchanges a parent's split rule with a child's; \code{bart} ships it at zero because at forests of 75 trees and more dropping it changed accuracy, coverage and mixing little in simulation (see NEWS), and \code{bartBT} keeps it at 0.1 to match BayesTree. With \code{n.trees = 1} it is the only move that rotates a rule up the tree. A \code{"perturb"} element displaces one node's split point by a single cut position while keeping its variable and the tree's shape; it defaults to zero, and only ordinal (numeric) columns can be perturbed. A \code{"rule_gibbs"} element takes one split whose two children are both leaves and replaces its rule with a draw from every cut of every numeric or ordered variable, each with its probability given the data and the rest of the tree, so the draw is always kept. Each use reads the split's rows once for every such variable, so with many variables it is much slower than the other moves. It defaults to zero. A split on an unordered factor is left as it is.
   }
   \item{keepsampler}{
     Logical that can be used to save the underlying \code{\link{dbartsSampler-class}} object even if \code{keeptrees} is false.
   }
   \item{object}{
     An object of class \code{bart}, returned from either the function \code{bartBT} or \code{bart}.
   }
   \item{newdata}{
     Test data for prediction. Obeys all the same rules as \code{x.train}, except that on a fit with a factor column a numeric matrix is refused by name, and a data frame is given. For the training rows with some variables changed, write \code{\link{at}}, as in \code{at(z = 1 - z)}. For a variable of a formula that is not a column of the data, see \code{newdata} in \code{\link{bart}}. An unnamed matrix is read in the fit's column order, with no message. Left out (or \code{NULL}), \code{predict} returns each \code{type} at the training rows from the draws the fit stored, as \code{extract} with \code{sample = "train"} does, and needs no saved trees (\code{type = "survival"} on a hazard fit is the exception: it gives one curve for each subject and does need them; see \sQuote{Survival Curves}); an \code{offset} given then replaces the fit's own at the training rows, one value or one per training row; \code{weights} replace the fit's own weights for the training rows' \code{"ppd"} draws, one value or one per training row, acting as they do at \code{newdata} for each family (see \code{type}); and \code{bases} replace the fit's own bases there (see \code{bases}). The offset and the weights are checked against the number of training rows, one value or one per row, and weights, here and at \code{newdata}, are a vector or a one-column matrix, a matrix of several columns, a data frame or a list being refused. A missing value in a per-row offset or weights is answered by \code{na.action} exactly as at \code{newdata}: the default and \code{na.fail} refuse it, \code{na.pass} returns that row with \code{NA} draws, \code{na.omit} drops the row from the result and \code{na.exclude} pads it back as \code{NA}; a single missing value is always refused. The weights' values are looked at, as at \code{newdata}, by a \code{"ppd"} draw alone, which refuses those its family cannot take, and any other type takes whatever they hold. The bases are checked as at \code{newdata}. None needs saved trees, but for \code{type = "survival"} on a hazard fit, and a fit kept without its training draws is refused by name.
   }
   \item{offset}{
     For \code{predict}: an optional offset for \code{newdata}, applied the same way \code{\link{dbarts}}'s \code{offset.test} is at fit time. It shifts the PREDICTED rows, not the training ones - a different channel from \code{offset.test}, which is why it carries its own name rather than that one's. \code{NULL} (the default, when missing) takes the fit's own offset: its \code{binaryOffset}, and the \code{offset()} terms and \code{offset} argument of a formula fit evaluated on \code{newdata}. A vector that is not a column of the data holds only the training rows' values, as does the \code{offset} of a fit to a matrix or a data frame of predictors, so \code{predict} then stops and asks for an \code{offset}, which takes its place. A given \code{offset} is added to a \code{binaryOffset} of one number. Refused, by name, with \code{type = "forest"}: an offset shifts the recombination of the forests, never any one forest's own total, so it belongs to the arithmetic under \sQuote{Value} rather than to what comes back. On an amplitude-coupled fit's combined arms (\code{type = "ev"}, \code{"ppd"}, \code{"bart"}) it is that recombination, and enters the sum of trees before the family's link, exactly as it does for a single forest.
   }
   \item{sampleronly}{
     Builds the sampler from its arguments and returns it without running it. Useful to use the \code{bartBT} interface in more complicated models. With \code{keeptrees = TRUE} the sampler keeps its trees, whatever \code{nskip} is.
   }
   \item{x}{
     Object of class \code{bart}, returned by function \code{bartBT}, which contains the information to be plotted.
   }
   \item{plquants}{
     In the plots, beliefs about \eqn{f(x)} are indicated by plotting the posterior median and a lower and upper quantile. \code{plquants} is a double vector of length two giving the lower and upper quantiles.
   }
   \item{cols}{
     Vector of two colors. First color is used to plot the median of \eqn{f(x)} and the second color is used to plot the lower and upper quantiles.
   }
   \item{type}{
     The quantity to be returned by generic functions. Options are \code{"ev"} - samples from the posterior of the individual level expected value, \code{"bart"} - the sum of trees component; same as \code{"ev"} for linear models but on the latent scale (probit or logistic, matching the fit's family) for binary ones, \code{"ppd"} - samples from the posterior predictive distribution, \code{"loglik"} - for \code{extract} only, the log-likelihood of each training observation at each posterior draw (a row whose weight is a count has its value multiplied by the count; a row of weight 0, a count of 0 as a precision of 0, or masked out of the data, is not in the likelihood and is \code{NaN}, its column kept so the columns stay the training rows, so drop those columns before handing the matrix to a tool such as \pkg{loo}), \code{"trees"} - a data frame with tree information for when model was fit with \code{keepTrees} equal to \code{TRUE}, and \code{"forest"} - for \code{extract}, \code{predict} and \code{fitted}, the per-forest channels of an amplitude-coupled multi-forest fit (see \code{forest}, \code{contribution}, and the \code{forestFits}/\code{glue}/\code{bases} components under \sQuote{Value}); an error naming the reason on any other fit, a \code{\link{bart}} multinomial one included, whose K forests are per-category latents rather than additive components of one location. \code{extract(type = "forest")} reads the stored channel, of the training rows or, with \code{sample = "test"}, of the test rows, while \code{predict(type = "forest")} replays each forest at \code{newdata}; both report the raw per-forest total, leaving the recombination to the caller, where the combined arms (\code{"ev"}, \code{"ppd"}, \code{"bart"}) perform it given the bases at those rows (see \code{bases}). \code{fitted(type = "forest")} is the posterior mean of what \code{extract} reports, a rows-by-forests matrix with \code{extract}'s dimnames, pooled over all samples and chains and refused wherever \code{extract} refuses it; it is each forest's own total BEFORE its basis and amplitude multiply it, so it is not that forest's contribution to the fitted value, and \code{residuals} refuses it. For \code{"ppd"}, a weighted logistic fit draws the number of successes among the observation-count weight, \eqn{\mathrm{Binomial}(w_i, p_i)}{Binomial(w_i, p_i)} (see \code{weights}), and \code{weights} given to \code{predict} on a probit or logistic fit are likewise trial counts, positive integers, each new row drawing \eqn{\mathrm{Binomial}(w_i, p_i)}{Binomial(w_i, p_i)}, an aft (survival) fit draws on the log-time scale (the fit models \eqn{\log T}{log T}), a \code{family = student()} fit draws \eqn{f + \sigma t_\nu / \sqrt{w_i}}{f + sigma t_nu / sqrt(w_i)} at each draw's own \eqn{\sigma}{sigma} and \eqn{\nu}{nu} (the fit's \code{$resid.df}), and a heteroscedastic fit (\code{\link{dbarts}}'s \code{variance}) draws its noise at that observation's own \eqn{s(x_i)/\sqrt{w_i}}{s(x_i)/sqrt(w_i)}. For \code{"loglik"}, gaussian fits evaluate \eqn{y_i \mid x_i \sim N(\hat{f}(x_i), \sigma^2 / w_i)}{y_i | x_i ~ N(f(x_i), sigma^2 / w_i)} in logs at each draw of \eqn{f} and \eqn{\sigma}{sigma} - or, for a heteroscedastic fit, \eqn{y_i \mid x_i \sim N(\hat{f}(x_i), s^2(x_i) / w_i)}{y_i | x_i ~ N(f(x_i), s^2(x_i) / w_i)} at each draw of \eqn{f} and \eqn{s}, a \code{family = student()} fit the corresponding marginal \eqn{t_\nu}{t_nu} density at that draw's \eqn{\nu}{nu} (the fit's \code{$resid.df}) rather than the normal one, binary fits evaluate the Bernoulli log-likelihood of the fitted probability, multiplied for a weighted logistic fit by the observation-count weight \eqn{w_i}, and an aft fit contributes the log density for an event and the log survival tail \eqn{\log P(T > C)}{log P(T > C)} for a right-censored observation, both on the log-time scale: an event's term is the density of \eqn{\log T}{log T}, which exceeds the density of \eqn{T}{T} by \eqn{\log t}{log t}, so to compare with a model of \eqn{T}{T}, subtract \eqn{\log t}{log t} at each event. When chains are combined the result is a samples-by-observations matrix directly consumable by WAIC/PSIS-LOO implementations such as those in the \pkg{loo} package; the chains-first convention is kept, so a per-chain array (\code{combineChains = FALSE}, dimension chains-by-samples-by-observations) is reordered to the draws-by-chains-by-observations that \code{loo::relative_eff} expects with \code{aperm(x, c(2, 1, 3))}. To synergize with \code{\link{predict.glm}}, \code{"response"} can be used as a synonym for \code{"ev"} and \code{"link"} can be used as a synonym for \code{"bart"}; the \code{\link{bart}} extended-family methods take the same two synonyms, each against its own set of types. \code{extract} also takes \code{"sigma"}, \code{"k"} and \code{"leaf.prior.sd"}, the residual scale, the leaf prior's \code{k} and its standard deviation, and \code{"varcount"}, the per-predictor split counts shaped as \code{"ev"} is with predictors in place of observations - none of them per-observation, so a supplied \code{sample} is refused by name on all of them. A parameter the fit sampled comes back as its draws, a chain-combined vector or (\code{combineChains = FALSE}) a chains-by-samples matrix; one the fit held fixed comes back as that one number, under either \code{combineChains}, and \code{forest} selects among the forests of a fit with several (see \code{forest} below and the \sQuote{Leaf prior parameter \code{k}} subsection). \code{sigma} on a weighted fit is the scale at weight 1 (row i's is \eqn{\sigma / \sqrt{w_i}}{sigma / sqrt(w_i)}); on a \code{family = student()} fit it is the t scale, not the standard deviation. A fit whose family has no residual scale to estimate - probit, logistic, hazard, and the ordinal, negative-binomial and multinomial fits of \code{\link{bart}} - answers \code{"sigma"} with 1, as \code{\link[stats]{sigma}} does on a binomial \code{glm}. A heteroscedastic fit's \code{"sigma"} is its per-observation scale \eqn{s(x)}, laid out as \code{"ev"} is and taking \code{sample}: \code{extract} returns the stored \code{s.train} or \code{s.test}, and \code{predict}, which takes \code{"sigma"} on such a fit only, evaluates the variance forest at \code{newdata} (refusing \code{weights}, since a case weight does not change \eqn{s(x)}). \code{"survival"} - for \code{extract} and \code{predict}, on an aft or a hazard fit alone - gives draws of the probability of surviving past each of \code{times}; see \sQuote{Survival Curves}. For information on extracting trees, see the subsection below.
   }
   \item{times}{
     For \code{type = "survival"}, the times to give the survival probabilities at: positive numbers on the scale of the response, not its logarithm. An aft fit needs them. A hazard fit gives those of its period grid, \code{object$periods}, when they are left out. With any other \code{type} they are refused.
   }
   \item{sample}{
     Either \code{"train"} or \code{"test"}. It is \code{extract}'s and \code{fitted}'s own argument - \code{fitted} is always the training rows - and is refused by name on \code{predict}, whose stored train and test channels are \code{extract}'s \code{sample} instead; also refused by name on \code{extract(type = "sigma")}/\code{"k"}/\code{"leaf.prior.sd"}/\code{"varcount"}, none of them per-observation (\code{"sigma"} excepted on a heteroscedastic fit, where it is).
   }
   \item{forest}{
     For \code{extract(type = "forest")}, \code{extract(type = "trees")} and \code{predict(type = "forest")}: which forest(s) to return, by 1-based position, as base R reads a list element by number, or by label (a string; see \code{\link{forest}}), \code{"forest1"}, \code{"forest2"}, \dots naming position \emph{i} when a forest is selected (the margins themselves are named by the forests' labels, as \code{forest<i>} for a forest with none); \code{NULL} (the default) returns every forest. For \code{type = "forest"} the returned array always keeps the trailing forest margin, subset to the requested forests, even when only one is selected; \code{type = "trees"} returns a data frame and keeps no such margin. For \code{extract(type = "k")} and \code{extract(type = "leaf.prior.sd")} on a fit with several forests, it selects among the per-forest entries, which both name by the forests' labels (the entry itself for a single forest). Selecting a forest outside those is refused by name: every other arm has already recombined the forests into the location it reports, except \code{"sigma"} (a model parameter with no forest axis) and \code{"varcount"} (which already keeps every forest on its own trailing margin), each naming its own reason instead.
   }
   \item{bases}{
     For \code{predict} on an amplitude-coupled multi-forest fit: the bases each forest's amplitudes multiply AT the predicted rows, which off the training rows only the caller knows. A list with one entry per forest, in the forests' order, or with entries named by the forests' labels (\code{forest<i>} also selects position i), entry k either \code{NULL} (for a forest that declared no basis, whose amplitude multiplies an implicit all-ones column) or a value of the class the forest was created with, which decides what it multiplies (see \code{\link{forest}}'s \code{basis} item) and cannot change. A single string names a column of \code{newdata}, \code{bases = "dose"} reading \code{newdata$dose}, on any number of rows, one included; a level is given as a factor, \code{factor("trt", levels = c("ctl", "trt"))} on one row. For a forest of levels, created with a factor, a character vector or a logical vector, hand over a factor, a character vector or a logical vector: its levels are matched to the forest's by name and not by position, a level of the forest that no row has is a column of zeros, and a row at a level the forest does not have, or at \code{NA}, is refused. Numbers are refused for such a forest, a factor's indicator columns among them: hand over the factor itself, \code{fit$bases} holding it. For a forest of numbers, hand over its one numeric column, a vector or a matrix of one column; several columns, a factor, a character vector and a logical vector are refused (\code{as.numeric()} of a logical vector is its 0/1 column). Either way it is required to have \code{nrow(newdata)} rows, or as many rows as the fit has training rows when \code{newdata} is left out; with no \code{newdata}, \code{bases} replace the fit's own at the training rows, which is the counterfactual at the rows the fit was made on. The fit is then rebuilt draw by draw from the per-forest channels it stores (\code{forestFits}, \code{glue} and \code{bases}; see \sQuote{Value}), with no saved trees, every \code{type} reading off the rebuilt total, and an \code{offset} given with them applies as well; a fit kept without those channels (\code{keepFits}, \code{keepTrainingFits} or \code{keepForestFits} \code{= FALSE}) is refused, saying which to set. A missing value is refused on a row the prediction keeps and passed by on a row the \code{na.action} drops (see \code{\link{na.keepPredictors}}). A named entry selects the forest whose label it is and an unnamed one the forest at its position, in any order and any subset; a forest no entry names has at \code{newdata} the basis its code gives there, as with \code{bases} left out, and two entries for one forest are refused. When exactly one forest carries a basis the bare value may be given on its own, without the list: for a Bayesian causal forest fit with its arm as \code{factor(z)}, \code{bases = factor(zstar, levels = levels(factor(z)))} is the counterfactual arm being predicted under, and \code{bases = fit$bases} at the training rows is the training fit, to rounding. With no \code{newdata} a \code{NULL} entry for a forest that carries a basis is refused, as at \code{newdata}, since it does not stand for the fit's own; the message names the way to keep the fit's own bases and change others, \code{b <- fit$bases; b[[2]] <- z1; predict(fit, bases = b)}. Unlike at fit time, a column of all zeros on a forest of numbers and, on a forest of levels, a factor or a character vector with every row at one of the forest's levels are accepted, since a constant arm is the point of a counterfactual. \code{NULL} (the default) builds each basis again from \code{newdata} when the fit's forest wrote it as code, in a \code{\link{bart}} or \code{\link{dbarts}} formula's \code{forest()} term or in a \code{forests} list (it then needs the columns of the fit's data that basis names, coded against the fit's own factor levels; see \code{\link{forest}}'s \code{basis} item), and is an error naming the forest when the basis was handed over as a value or needs a variable that had a value for every fitted row and is no column of \code{newdata}. Refused on a single-forest fit, and with \code{type = "forest"}, which reports each forest's total before any basis. Once \code{$setForestBasis} was called on the fit's sampler, \code{predict} at \code{newdata} is an error, with \code{bases} or without, since the draws the sampler keeps were not all made with one basis; the sampler's own \code{predict} with \code{current = TRUE} gives the predictions of its current trees (see \code{\linkS4class{dbartsSampler}}).
   }
   \item{contribution}{
     For \code{extract(type = "forest")} only: \code{FALSE} (the default) returns the raw per-forest total \code{forestFits} already carries (see \sQuote{Value}). \code{TRUE} instead returns each selected forest's per-observation CONTRIBUTION to the fit, \eqn{(\mathrm{basis}_k \, \mathrm{glue}_k) \times \mathrm{forestFits}_k}{(basis_k \%*\% glue_k) * forestFits_k}, computed on demand from the stored \code{forestFits}, \code{glue}, and \code{bases}, or \code{forestFits.test} and \code{bases.test}, rather than stored itself.
   }
   \item{na.action}{
     For \code{predict}: what to do with the rows of \code{newdata} that have missing values, and, with no \code{newdata}, the training rows whose per-row \code{offset} or \code{weights} has one; see \sQuote{At Prediction} in \code{\link{na.keepPredictors}}.
   }
   \item{ci.level}{
     For \code{fitted} and \code{predict}, an optional single number in \eqn{(0, 1)}. When \code{NULL} (the default), each generic returns what it always has: \code{fitted} the posterior mean, \code{predict} the full array of posterior samples (see \code{type} above), unsummarized. When given, the result is instead a matrix with one row per observation and columns \code{est} (the posterior mean), \code{ci.lower}, and \code{ci.upper} giving a symmetric credible band at that level, pooled over all samples and chains; at new rows that takes the fit's saved trees, and without them it is an error. The kind of interval follows \code{type}: \code{"ev"} yields a credible interval for the conditional mean (a probability for binary responses), \code{"ppd"} a prediction interval that additionally carries the residual noise (and so is wider), and \code{"bart"} a credible interval on the latent scale. A row with no draws, a weight-0 row of a posterior predictive draw (see \code{weights}), has \code{NA} in all three columns. For \code{fitted(type = "forest")} it returns the rows-by-forests-by-3 array of \code{est}, \code{ci.lower} and \code{ci.upper}, as for a multinomial fit; \code{predict(type = "forest")} refuses it by name, since that arm reports each forest's own total before any basis. It is also refused on \code{residuals}, where it would band a constant minus an increasing triple and so mislabel two of its three columns; take \code{y - fitted(object, ci.level = )} instead, where the reversal is visible at the call site. \code{predict(type = "survival")} refuses it too: take the quantiles of its draws, as in \sQuote{Examples}.
   }
   \item{\dots}{
     Additional arguments passed on to \code{plot} (via \code{plot.bart}), or to the sampler's \code{getTrees} method via \code{extract} when \code{type} is \code{"trees"} (\code{chainNums}, \code{sampleNums}, \code{treeNums}, \code{newdata}, \code{forest}; see \sQuote{Extracting Trees} below) - the one place, with \code{extract(type = "survival")}, which takes \code{offset} and \code{na.action} (see \sQuote{Survival Curves}), where a name belonging to a sibling method is still accepted rather than refused. Elsewhere, a name that is a formal on \code{predict}, \code{extract}, \code{fitted}, or \code{residuals} but foreign to the method actually called is refused by name rather than silently discarded. Any other unrecognized name warns instead - a warning, not an error, so that a subclass method forwarding its own formals through \code{\link{NextMethod}} is never refused for an argument its caller legitimately supplied.
   }
}
\details{
  A fit in which every predictor holds one value on the rows kept, those of weight 0 left out, is refused, naming the columns, as by \code{\link{bart}}; \code{sampleronly = TRUE} returns the sampler without the check.

  BART is an Bayesian MCMC method. At each MCMC interation, we produce a draw from the joint posterior \eqn{(f, \sigma) \mid (x, y)}{(f, \sigma) | (x, y)} in the numeric \eqn{y} case and just \eqn{f} in the binary \eqn{y} case.

  Thus, unlike a lot of other modeling methods in R, \code{bartBT} does not produce a single model object from which fits and summaries may be extracted. The output consists of values \eqn{f^*(x)}{f*(x)} (and \eqn{\sigma^*}{\sigma*} in the numeric case) where * denotes a particular draw. The \eqn{x} is either a row from the training data (\code{x.train}) or the test data (\code{x.test}).

  \subsection{Decision Rules}{
    Decision rules for any tree are of the form \eqn{x \le c}{x <= c}  vs. \eqn{x > c} for each \sQuote{\eqn{x}} corresponding to a column of \code{x.train}. \code{usequants} determines the means by which the set of possible \eqn{c} is determined. If \code{usequants} is \code{TRUE}, then the \eqn{c} are a subset of the values interpolated half-way between the unique, sorted, finite values obtained from the corresponding column of \code{x.train}. If \code{usequants} is \code{FALSE}, the cutoffs are equally spaced across the range of finite values taken on by the corresponding column of \code{x.train}; an infinite value falls past an end cutoff, as it does on the quantile grid.

    The number of possible values of \eqn{c} is determined by \code{numcut}. If \code{usequants} is \code{FALSE}, \code{numcut} equally spaced cutoffs are used covering the range of values in the corresponding column of \code{x.train}; a cutoff is held once, so a column whose range is too narrow to hold that many distinct ones gets fewer, and a constant column gets one, where dbarts 0.9-34 repeated them. A column with at least two and fewer than \code{numcut} distinct finite values instead gets one cutoff half-way between each pair of neighboring values, the cutoffs \code{usequants = TRUE} gives it, and the tree prior and every proposal choose among them in proportion to the width of the gap each sits in, so a 0/1 column has one cutoff where dbarts 0.9-34 and BayesTree placed \code{numcut}; a gap's chance of being split is theirs to within one cutoff's share, but no move is proposed among cutoffs that split the same rows, so such fits draw differently. Where two neighboring values are adjacent doubles, so their half-way value rounds onto one of them, the cutoff is the lower value, under either rule. If \code{usequants} is \code{TRUE}, then for a variable the minimum of \code{numcut} and one less than the number of unique elements for that variable are used. When the half-way values outnumber \code{numcut}, the ones used are spread evenly over all of them: with \eqn{M} half-way values and \eqn{m} = \code{numcut}, cutoff \eqn{k}, counting from one, is the half-way value at position \eqn{\lfloor (2k - 1) M / (2m) \rfloor + 1}{floor((2k - 1) M / (2m)) + 1}, so the cutoffs reach both ends of the variable. dbarts 0.9-34 and BayesTree stepped through them from the bottom at a fixed stride and could stop well short of the top, leaving that part of the variable without a cutoff; fits with \code{usequants = TRUE} on such a variable therefore generally differ from theirs.
  }
  \subsection{Leaf prior parameter \code{k}}{
    The amount of shrinkage of the leaf parameters is controlled by \code{k}. \code{k} can be given as either a fixed, positive number, or as any value that can be used to build a supported hyperprior. These are \code{halfcauchy(scale)} (see \code{\link{dbartsPriors}}) and \code{chi(df, scale)}, a \eqn{\chi_\nu s}{chi_nu s} prior, where \eqn{\nu}{nu} is a degrees of freedom and \eqn{s} is a scale. Both values must be positive and the degrees of freedom finite (an infinite \eqn{\nu}{nu} would put \code{k} at infinity, which \code{k = Inf} states); the scale can be infinite, which yields an improper prior, which is interpreted as just the polynomial part of the distribution. If \eqn{\nu}{nu} is 1 and \eqn{s} is \eqn{\infty}{Inf}, the prior is \dQuote{flat}.

    For BART on binary outcomes, the degree of overfitting can be highly sensitive to \code{k} so it is encouraged to consider a number of values. The default hyperprior for binary \code{bart}/\code{dbarts} fits, \code{chi(1.5, 2)}, centers the sampled \code{k} near the field-standard fixed value of 2 (prior median 1.9) while adapting to the data; pass \code{k = 2} for the fixed BART-package default. Crossvalidation may still be helpful, and running for a short time with a flat prior (\code{scale = Inf}) can show the range of \code{k} values the data are consistent with.

    A fit stores the \code{k} its sampler recorded, whatever terms the leaf prior was named in (\code{k}, or \code{sd} through \code{leaf.prior}; see \code{\link{dbartsPriors}}); \code{extract(type = "k")} returns it on every fit; on a fit with several forests under a drawn \code{k} it is a list named by the forests' labels, the group's draws for each forest sharing a total and 1, the value \code{k} is pinned at, for any other, as \code{leaf.prior.sd} is. It is relative to the data's scale, which the fit stores as \code{leaf.prior$k.scale}, whatever terms the prior was named in: under an \code{sd}-named prior it is that scale over the spread, a held \code{sd} being stored as the held \code{k} that states it. \code{extract(type = "leaf.prior.sd")} returns the \code{k.scale} over \code{k}, or a held \code{sd} as it was named: the prior standard deviation of the forest's total, which is the spread the leaf prior states, in the units the forest fits - the response's on a gaussian or Student-t fit, log time on an accelerated failure time fit, the latent scale of the link on a probit, logistic or ordinal fit, and the log mean on a negative-binomial fit. What the standard deviation is the standard deviation of depends on the leaf model: the leaf value for a constant leaf and each coefficient for a linear leaf. Under a monotone constraint the total's prior spread runs a few percent wider than this number. On a fit with several forests it is each forest's \code{sd} as the sampler's \code{$getLeafPrior()} reported it when the run ended (see \code{\link{dbartsSampler}}), in the response's units: the number the forest stated, or its default, before its amplitude multiplies the forest, and for a forest on a numeric column per unit of that column, named by it. A forest sharing one prior total under a drawn \code{k} has draws there instead, its \code{k.scale} over the group's \code{k}, and \code{summary} tabulates that \code{k}, or that \code{leaf.prior.sd} where the total was named by an \code{sd}. It comes back as a list named by the forests' labels, or as the entry itself that \code{forest} selects; \code{k} is pinned at 1 on each. A hurdle fit returns a list of its zero and positive parts, each in its own units.
  }
  \subsection{Generics}{
    \code{bartBT} supports \code{\link{fitted}} to return the posterior mean of a predicted quantity, as well as \code{\link{predict}} to return a set of posterior samples for a different sample. In addition, the \code{extract} generic can be used to obtain the posterior samples for the training data or test data supplied during the initial fit.

    Using \code{predict} with a \code{bart} object requires that it be fitted with the option \code{keeptrees}/\code{keepTrees} as \code{TRUE}. Keeping the trees for a fit can require a sizable amount of memory and is off by default.

    All generics return values on the scale of expected value of the response by default. This means that \code{predict}, \code{extract}, and \code{fitted} for binary outcomes return probabilities unless specifically the sum-of-trees component is requested (\code{type = "bart"}). This is in contrast to \code{yhat.train}/\code{yhat.test} that are returned with the fitted model.

    \code{residuals} returns \eqn{y} minus \code{fitted(object, type = type, sample = "train")}; the default \code{type = "ev"} gives ordinary response-scale residuals, so for a binary fit this is \eqn{y - P(Y = 1 \mid x)}{y - P(Y = 1 | x)}. Binary fits do not have \code{yhat.train.mean}/\code{yhat.test.mean} components (see \sQuote{Value}); use \code{fitted} to obtain the equivalent posterior-mean probabilities directly. \code{residuals} is always against the training response, so \code{sample} is refused by name; \code{ci.level} is refused too (see its own entry above).
  }

  \subsection{Saving}{
    \code{\link{save}}ing and \code{\link{load}}ing a fitted BART object for use with \code{predict} requires that it be fit with \code{keeptrees}/\code{keepTrees} as \code{TRUE}. A fit that keeps its trees stores the sampler's tree and generator state at the end of the fit, so it saves and reloads whole, \code{predict}, \code{extract(type = "trees")} and the sampler's \code{plotTree} working on the reloaded fit; the same holds for \code{\link{bart}}'s own-class families - \code{family = "multinomial"}, \code{"ordinal"}, and \code{"nbinom"} - and for each part of a \code{family = "hurdle.lognormal"} fit. A user who runs the kept sampler further calls \code{storeState()} on it again before saving: \code{bartFit$fit$storeState()}. The state duplicates the trees on the R side and can exceed the fit's own sample blocks. A fit whose sampler was saved without a stored state reloads, but \code{predict}, \code{extract(type = "trees")}, and the sampler's \code{plotTree} all stop identically, each with an error naming \code{storeState()}.
  }

  \subsection{Reproducibility}{
    See the Reproducibility section of \link{bart}: it covers \code{seed} versus \code{\link{set.seed}}, chains and thread count, and continuing, copying, or restoring a sampler, in full for both \code{bartBT} and \code{\link{bart}}.
  }

  \subsection{Extracting Trees}{
    When a model is fit with \code{keeptrees} (\code{bartBT}) or \code{keepTrees} (\code{bart}) equal to \code{TRUE}, the generic \code{extract} can be used to retrieve a data frame containing the tree fit information. In this case, \code{extract} will accept the additional, optional arguments: \code{chainNums}, \code{sampleNums}, and \code{treeNums}. Each should be an integer vector detailing the desired trees to be returned. A further optional argument \code{newdata} routes a new set of predictors (in the same form accepted by \code{predict}) through the frozen trees so that the \code{n} column counts those observations instead of the training data. A last optional argument \code{forest} - a single position or label, a vector of them, or the default \code{NULL} for every forest (a label is a string, as \code{extract(type = "trees", forest = "dose")} reads it; see \code{\link{forest}}) - selects among a fit's forests (only an amplitude-coupled multi-forest fit - one more forest per additional \code{forest()} term or \code{forests =} entry - or a \code{"bartMultinomial"} fit's K categories, carry more than one); see \code{\linkS4class{dbartsSampler}}'s \code{forest} item.

    The result of \code{extract} will be a data frame with columns:
    \itemize{
      \item \code{forest} - which forest the row belongs to, a factor whose levels are the forests' labels in forest order (\code{forest<i>} for a forest with none, as the fit's other per-forest results are named), so that \code{trees$forest == "z"} selects a forest and \code{as.integer(trees$forest)} gives its position, and the levels are all of the fit's forests whichever the frame holds; present only on a fit with several forests (a \code{"bartMultinomial"} fit, or one declared with \code{forests =} naming more than one); a single-forest fit has no such column, and still accepts \code{forest = 1}. The sampler's own \code{getTrees} numbers the forests from 1 instead
      \item \code{chain}, \code{sample}, \code{tree} - index variables; \code{chain} is always present, 1 on a single-chain fit, since tree draws cannot be combined across chains (the sampler's own \code{getTrees} omits it at one chain)
      \item \code{n} - number of observations in node, drawn from the training data or from \code{newdata} when supplied
      \item \code{var} - either the index of the variable used for splitting (the position of its name in \code{colnames(extract(fit, "varcount"))}) or -1 if the node is a leaf
      \item \code{value} - either the value such that observations less than or equal to it are sent down the left path of the tree or the predicted value for a leaf node; for a split on an ordered factor, the levels counted from 1 as \code{as.integer(x)} counts them, so \code{as.integer(x) <= value} replays it
      \item \code{directions} - present when a predictor is a factor: for a split on an unordered or ordered factor, one \code{"L"} or \code{"R"} character per level, in level order, giving the branch that level is sent down; \code{NA} for other splits and for leaves
    }
    The order of nodes in the result corresponds to a depth-first traversal, going down the left-side first. The names of variables used in splitting can be recovered by examining the column names of \code{extract(fit, "varcount")} for a fitted \code{bartBT} or \code{bart} model. See the package vignette \dQuote{Working with dbarts Saved Trees}.

    To plot one tree, fit with \code{keepTrees = TRUE} (\code{keeptrees} in \code{bartBT}) and call the \code{plotTree} method of the fit's sampler, as in \code{fit$fit$plotTree(treeNum = 1, chainNum = 1, sampleNum = 3)}; see \code{\linkS4class{dbartsSampler}}. \code{chainNum} is needed on a fit of more than one chain, as \code{bart}'s are by default. A hurdle fit has two samplers, \code{fit$zero$fit} and \code{fit$positive$fit}. A fit made without its trees has no sampler, unless \code{keepSampler = TRUE} kept it, and the call then stops with R's \code{attempt to apply non-function}.

    A fit made with \code{keeptrees}/\code{keepTrees} \code{FALSE} but a sampler kept anyway (\code{keepSampler = TRUE}, or a \code{bart} fit with \code{fit} present per \sQuote{Value} below) still answers \code{extract(fit, "trees")}, the same fallback the sampler's \code{\link[=dbartsSampler-class]{plotTree}} uses: the frame holds the sampler's CURRENT trees rather than a saved history, so it carries no \code{sample} column and reflects whatever predictors and structure the sampler holds at the time of the call, not a fixed draw.
  }
}
\value{
  \code{bartBT} and \code{\link{bart}} return lists assigned the class \code{bart} for the shared gaussian/probit/logistic/aft/hazard* families (\code{bart} reaches further response families under their own list classes and generics; see \code{\link{bart}}'s Value section). For applicable quantities, \code{ndpost / keepevery} samples are returned. In the numeric \eqn{y} case, the list has components:

  \item{\code{call}}{
    The matched call, or \code{NULL} when the fit was made with \code{keepcall}/\code{keepCall} equal to \code{FALSE}.
  }
  \item{\code{yhat.train}}{
    A array/matrix of posterior samples. The \eqn{(i, j, k)} value is the \eqn{j}th draw of the posterior of \eqn{f} evaluated at the \eqn{k}th row of \code{x.train} (i.e. \eqn{f^*(x_k)}{f(x_k)}) corresponding to chain \eqn{i}. When \code{nchain} is one or \code{combinechains} is \code{TRUE}, the result is collapsed down to a matrix: with \eqn{m = }\code{ndpost \%/\% keepevery} draws kept per chain, row \eqn{r} is chain \eqn{1 + (r - 1) \%/\% m}'s draw \eqn{1 + (r - 1) \%\% m} - chain 1's whole run first, then chain 2's, and so on (chain-major), not interleaved draw by draw. Every collapsed field a fit returns (\code{sigma}, \code{k}, \code{varcount}, ...) uses this same row order, so row \eqn{r} of one pairs with row \eqn{r} of another - e.g. \code{sigma[r]} is the residual scale that produced \code{yhat.train[r, ]}.
  }
  \item{\code{yhat.test}}{
    Same as \code{yhat.train} but now the \eqn{x}s are the rows of the test data.
  }
  \item{\code{yhat.train.mean}}{
    Vector of means of \code{yhat.train} across columns and chains, with length equal to the number of training observations passed in: on \code{bart}, \code{NA} at a row dropped for a missing response, which \code{yhat.train} leaves out.
  }
  \item{\code{yhat.test.mean}}{
    Vector of means of \code{yhat.test} across columns and chains.
  }
  \item{\code{sigma}}{
    Matrix of posterior samples of \code{sigma}, the residual/error standard deviation; absent on a heteroscedastic fit, which has no scalar residual scale and whose scale draws are \code{s.train}/\code{s.test}, and on a fit that held \code{sigma}, whose value is in \code{fixed}. Dimensions are equal to the number of chains times the number of samples unless \code{nchain} is one or \code{combinechains} is \code{TRUE}, in which case it collapses to a vector in the same chain-major order as \code{yhat.train} (see above), so combined \code{sigma[r]} pairs with combined \code{yhat.train[r, ]}.
  }
  \item{\code{first.sigma}}{
    Burn-in draws of \code{sigma}; absent where \code{sigma} is.
  }
  \item{\code{varcount}}{
    A matrix with number of rows equal to the number of kept draws and each column corresponding to a training variable. Contains the total count of the number of times that variable is used in a tree decision rule (over all trees). Row order (when combined) is \code{yhat.train}'s chain-major order (see above).
  }
  \item{\code{varprobs}}{
    Present only under a DART prior: the sampled split-variable probabilities, in the same layout as \code{varcount}. Each draw sums to one across variables. A column's weight is not its share of the splits: a yes/no column is used at most once on a path.
  }
  \item{\code{forestFits}, \code{glue}, \code{bases}}{
    Present only for an amplitude-coupled multi-forest fit: built through \code{\link{dbarts}}'s \code{forests =}, or through \code{\link{bart}}'s \code{forest()} formula term (see its \sQuote{Formula Terms} section); not reachable from \code{bartBT} directly, which has no multi-forest front door. \code{forestFits} is a (\code{n.chains} \eqn{\times}{x}, when uncombined) \code{n.samples} \eqn{\times}{x} number of training observations \eqn{\times}{x} K array: forest k's own RESPONSE-scale raw total at each draw, i.e. \eqn{\mathrm{response.scale} \times f_k(x)}{response.scale * f_k(x)}, with NO amplitude (\code{glue}) folded in - the same quantity the sampler's \code{$getForestFits} reports, up to that one scalar, a raw total of prior scale the forest's \code{sd}, whose coefficient has prior median 1 where it is drawn. The trailing margin is named by the forests' labels (a name in \code{forests}, else the text of the forest's \code{basis}, else \code{forest<i>} for a forest with neither; see \code{\link{dbarts}}'s \code{forests} item), as is every per-forest margin or list of the fit and of what \code{extract}, \code{fitted} and \code{predict} return, so one forest has one name everywhere. The labels also ride as a \code{"forest.labels"} attribute on the fit object, and beside it a \code{"forest.unit"} attribute holds the unit the forests' sds are stated in: \eqn{\mathrm{sd}(y)}{sd(y)} as the \code{sd} argument of \code{\link{forest}} takes it, or the link's error sd, which the header of the full block names. \code{glue} is the ragged (\code{n.chains} \eqn{\times}{x}, when uncombined) \code{n.samples} \eqn{\times}{x} sum(q_k) matrix of amplitudes multiplying each forest's basis columns, forest-major (the layout \code{$getForestAmplitudes} documents); its \code{"forest"} attribute names each column's forest. \code{bases} is a length-K list of each forest's basis (no draw axis), named by the forests' labels, one value for each training row the fit kept: for a forest of levels the factor, its levels those recorded when the fit was created, in the order of the forest's coefficients (\code{model.matrix(~ 0 + b)} of it is the block of indicator columns the amplitudes multiply, and \code{predict(fit, x, bases = fit$bases)} at the training rows is the training fit, to rounding); for a forest of numbers the matrix of its one column; \code{NULL} for a forest with no declared basis, whose amplitude then scales an implicit all-ones column. Together, with each factor in \code{bases} taken as its indicator columns, they reconstruct the training fit to rounding: \eqn{\hat y = \mathrm{response.shift} + \sum_k (\mathrm{bases}_k \, \mathrm{glue}_k) \times \mathrm{forestFits}_k}{yhat = response.shift + sum_k (bases_k \%*\% glue_k) * forestFits_k}, with \code{response.scale}/\code{response.shift} read from the sampler's \code{$getLeafPrior}. See \code{\link{extract}}'s \code{type = "forest"}. \code{predict(object, newdata, type = "forest")} reports the same quantity at NEW rows - an (\code{n.chains} \eqn{\times}{x}, when uncombined) \code{n.samples} \eqn{\times}{x} \code{nrow(newdata)} \eqn{\times}{x} K array, same trailing margin, same \code{forest} selection - replayed from the saved trees, and so requiring \code{keeptrees}/\code{keepTrees}. It carries no \code{glue}, no \code{response.shift} and no offset either, because off the training rows the bases are the caller's, so an offset is refused there rather than folded in and there is no \code{contribution} argument for the same reason. The identity itself is what \code{predict(object, newdata, type = "ev")} (or \code{"ppd"}, or \code{"bart"}) performs at those rows in one call, taking each \code{bases} entry's replacement - the basis that forest's amplitudes multiply at the new rows, for a Bayesian causal forest the factor of whichever assignment is being predicted under - through its own \code{bases} argument, or built again from \code{newdata} for a basis that was written as code. Written out by hand it remains the fallback for a caller holding only these components and no sampler. A fit one of whose bases was written as code, in a \code{forest()} term of a formula or in a \code{forests} list, additionally carries \code{basis.terms}, a length-K list named by the forests' labels holding for each such basis what builds it again at new rows (R's \code{\link[stats]{terms}} object for it, the levels of its factors, its text and the columns of the fit's data it names) and \code{NULL} for a forest with no basis or with one given as a value; it is absent when no basis was written as code.
  }
  \item{\code{forestFits.test}, \code{bases.test}}{
    Present only for an amplitude-coupled multi-forest fit with a test set: \code{forestFits} and \code{bases} at the test rows, each forest's basis worked out there from its code. For a test set given as \code{\link{at}} the last margin of \code{forestFits.test} is the settings, and \code{bases.test} has the rows of the first setting first.
  }
  \item{\code{basis.summary}}{
    Present only for an amplitude-coupled multi-forest fit made with \code{keepFits}, \code{keepTrainingFits} or \code{keepForestFits} \code{= FALSE}, in place of \code{bases}, \code{basis.terms} and \code{forestFits}, which each of those options drops; \code{glue} is kept. A list named by the forests' labels holding, for each forest, \code{NULL} where it has no basis, a factor of no rows with the basis's levels, or a list of a numeric basis's \code{mean}, \code{sd}, \code{range} and \code{constant} (whether it is constant over the rows in the likelihood), the numbers the printed block and \code{summary} read. That is five values a forest, the range being two, against one for each observation. Such a fit keeps \code{"forest.labels"}, \code{"forest.trees"} and \code{"forest.unit"}, so \code{extract} names and picks forests by label as on any fit of several forests, and its sampler, so \code{predict} at new rows, every \code{type} included, gives what the fit made with all three \code{TRUE} gives. Only the training rows are out of reach: \code{predict} without \code{newdata} and \code{extract(type = "forest")} name the options in their error.
  }
  \item{\code{n.forests}}{
    The forest count K, on every fit: 1 for a single forest.
  }
  \item{\code{row.names.train}, \code{row.names.test}}{
    The names of the training and test rows, which every per-observation output carries; absent when the rows are unnamed. See the row names paragraph of \code{\link{bart}}'s \sQuote{Value} section.
  }
  \item{\code{sigest}, \code{sigest.fallback}}{
    The rough error standard deviation (\eqn{\sigma}{sigma}) used in the prior. \code{sigest.fallback} is \code{TRUE}, and otherwise absent, where that was the standard deviation of the response because the linear regression had no residual degrees of freedom; it carries the attribute \code{weighted}, \code{TRUE}, where that standard deviation read weights other than 1.
  }
  \item{\code{resid.scale}, \code{resid.df}}{
    \code{resid.scale} is present only on a family with a residual distribution (\code{"gaussian"}, \code{"student"}, \code{"aft"}): the distribution's scale model, \code{"constant"} or \code{"forest"} for a heteroscedastic fit (\code{variance} on \code{\link{bart}}), whose draws are \code{s.train}/\code{s.test}. The distribution's shape is the family's own (see \code{\link{dbarts}}'s \code{family = student()}). \code{resid.df} is present only for a \code{student()} fit: the degrees of freedom \eqn{\nu}{nu} each draw was conditioned on, in \code{sigma}'s layout - a fixed \eqn{\nu}{nu} repeats its value, an estimated one gives that draw's grid value. \code{extract(type = "loglik")} reads both.
  }
  \item{\code{y}}{
    The input dependent vector of values for the dependent variable. This is used in \code{plot.bart}.
  }
  \item{\code{fit}}{
    Optional sampler object which stores the values of the tree splits. Required for using \code{predict} and only stored if \code{keeptrees} or \code{keepsampler} is \code{TRUE}.
  }
  \item{\code{n.chains}}{
    Information that can be lost if \code{combinechains} is \code{TRUE} is tracked here.
  }
  \item{\code{k}}{
    Optional matrix of posterior samples of \code{k}, as the sampler recorded them whatever terms the leaf prior was named in. Only present when \code{k} is modeled, i.e. there is a hyperprior. Collapses (when combined) in \code{sigma}'s chain-major order.
  }
  \item{\code{first.k}}{
    Burn-in draws of \code{k}, if modeled.
  }
  \item{\code{leaf.prior}}{
    The leaf prior the fit ran under, on every fit: the sampler's own reading as the run ended (\code{\link{dbartsSampler}}'s \code{getLeafPrior}), a list holding the prior as it was named, what its standard deviation is the standard deviation of, and \code{k.scale}, the value \code{k} is relative to. A list of such lists, named by the forests' labels, on a fit with several forests.
  }
  \item{\code{fixed}}{
    The scalars the sampler held fixed, a named list on every fit, empty when there are none: among \code{sigma}, \code{k} and \code{resid.df}, \code{shape} on a negative-binomial fit, and \code{amplitude} for each forest whose coefficient is held by \code{amplitude = fixed()}, each read from the sampler. A fixed \code{sigma} is the sampler's, the square root of the variance \code{fixed()} names; a fixed \code{k} on a fit with several forests is a vector named by forest, and a held \code{amplitude} is 1 for each held forest, named the same way. A held value is stored here and nowhere else: a fit that held \code{sigma} or \code{shape} has no \code{sigma}, \code{first.sigma} or \code{shape} channel, as one that held \code{k} has no \code{k}, and \code{plot}, \code{summary}, \code{extract}, the predictive draws, the log-likelihood and \code{predict} read the value from this list. A fit whose \code{sigma} is missing is therefore not necessarily a binary one: test \code{family} (or \code{fixed}), not the channel.
  }
  \item{\code{binaryOffset}}{
    Present only for a binary fit: the offset used, one value per training row.
  }
  \item{\code{offset}}{
    Present only for a fit trained with an offset: the training offset, one number per training row (or one number). \code{predict} with no \code{newdata} takes the fit's own offset off the stored draws and puts the \code{offset} it is given on, so it needs no saved trees. The same element is stored by every fit class \code{\link{bart}} returns, the multinomial one's an n x K matrix.
  }
  \item{\code{offset.test}}{
    Present only for a fit with a test set trained with a test offset: that offset, one number per test row. An \code{offset} given to \code{extract(type = "survival", sample = "test")} replaces it.
  }
  \item{\code{weights}, \code{weights.test}, \code{active}, \code{weights.type}}{
    \code{weights}, on every family, holds the weights the fit was given, over its rows, after \code{subset} and the \code{na.action}, so a probit, ordinal or nbinom fit keeps its 0/1 weights here as well as in \code{active}; weights identically 1, which a probit, ordinal, nbinom or multinomial fit treats as absent, are kept as given. A fit given none holds it as \code{NULL}, so \code{fit$weights} never matches \code{weights.test} or \code{weights.type} in part. \code{weights.test} holds a test sample's weights where it carried them. \code{active}, on a fit with an active-row mask or a probit, ordinal or nbinom fit given weights, is 1 at a row in the data set and 0 at a row out. \code{weights.type}, on every gaussian, Student-t or variance-forest fit, weighted or not, is \code{"precision"} or \code{"frequency"}, how its weights are read (\code{\link{bart}}'s \code{weights.type}); every other family fixes its reading, and its fits carry none.
  }
  \item{\code{family}}{
    The response family as specified, once \code{"auto"} has resolved: \code{"gaussian"}, \code{"student"}, \code{"probit"}, \code{"logistic"}, \code{"aft"}, \code{"hazard.probit"}, or \code{"hazard.logistic"} (the bare token \code{"hazard"} is recorded as \code{"hazard.probit"}). \code{predict}, \code{extract}, \code{fitted}, and \code{plot} look its link up from it to transform latent draws to probabilities, and stop on a token they do not know. For an \code{"aft"} fit, predictions and fitted values are on the LOG-TIME scale: these functions return the linear predictor \eqn{E[\log T \mid x]}{E[log T | x]}, exactly as for a gaussian fit of \eqn{\log T}{log T}, and never the time scale that \code{survreg} or \code{flexsurv} users might expect. The \code{type} aliases \code{"response"} and \code{"link"} are inert for \code{"aft"} - both return the same log-scale linear predictor; neither exponentiates. The posterior-median survival time is \code{exp} of the linear predictor, and \code{type = "survival"} gives survival-probability draws. A discrete-time hazard fit (\code{family = "hazard"}/\code{"hazard.logistic"}, reachable only through \code{\link{bart}}) records the binary link here (\code{"probit"}/\code{"logistic"}) - the fit IS that binary fit on the expanded rows - and carries a separate \code{$periods} element (the ordered period grid); \code{predict}/\code{extract} return the per-(subject, period) hazard through the link, and with \code{type = "survival"} the survival curves on that grid.
  }

  \item{\code{family.spec}}{
    The same family as a family object carrying its settings (a Student-t \code{df}, a hazard link and grid, a residual prior), such as \code{student(df = 3)} or \code{hazard(link = "probit")}. \code{family(object)} returns it.
  }

  In the binary \eqn{y} case, the returned list has the components \code{yhat.train}, \code{yhat.test}, and \code{varcount} as above, but not \code{yhat.train.mean}/\code{yhat.test.mean} or \code{resid.scale} - use \code{fitted} to get the posterior mean of \eqn{P(Y = 1 \mid x)}{P(Y = 1 | x)} instead. In addition the list has a \code{binaryOffset} component giving the value used.

  Note that in the binary \eqn{y}, case \code{yhat.train} and \code{yhat.test} are \eqn{f(x) + \mathrm{binaryOffset}}{f(x) + binaryOffset}. For draws of the probability \eqn{P(Y = 1 | x)}, apply the family's inverse link to these values: the normal cdf (\code{pnorm}) for \code{"probit"} fits, \code{plogis} for \code{"logistic"} ones.

  For continuous response fits, the \code{plot} method sets \code{mfrow} to \code{c(1, 2)} and makes two plots, unless \code{sigma} was held fixed, when it draws only the second. The first plot is the sequence of kept draws of \eqn{\sigma}{sigma} including the burn-in draws. Initially these draws will decline as BART finds a good fit and then level off when the MCMC has burned in. The second plot has \eqn{y} on the horizontal axis and posterior intervals for the corresponding \eqn{f(x)} on the vertical axis. For binary response fits, only this second kind of plot is drawn, with the posterior median of \eqn{P(Y = 1 \mid x)}{P(Y = 1 | x)} on the horizontal axis and its posterior interval on the vertical axis.

  For \code{print.bart}, the fit itself (\code{x}), returned invisibly; the call and a short synopsis (family, chain/tree/burn counts, kept-draw count) print to the console as the side effect. A fit of several forests adds a short block of one line for each, its label, what the forest multiplies, a numeric column's mean and sd, and the sd the forest resolved to (for a numeric column, per sd of the column as it now stands), with a last line pointing to \code{summary()}, which gives the full block (see the \code{sd} argument of \code{\link{forest}} for what to read in it); a fit made with \code{keepFits = FALSE} prints the same block, from its labels and tree counts and, in place of each basis vector, a few numbers it keeps (element \code{basis.summary}: a numeric column's mean, sd, range and whether it is constant over the rows in the likelihood, a factor's levels). A fit saved by dbarts 0.9-34 prints its call and then a note, as a message, that it cannot be read by this version and is to be refit; every other use of such a fit that needs its trees or sampler stops with that sentence.
}
\references{
Chipman, H., George, E., and McCulloch, R. (2010)
   BART: Bayesian additive regression trees.
        \emph{The Annals of Applied Statistics}, \bold{4}(1), 266--298.
        \doi{10.1214/09-AOAS285}.

Chipman, H., George, E., and McCulloch R. (2006)
   Bayesian Ensemble Learning.
   Advances in Neural Information Processing Systems 19,
   Scholkopf, Platt and Hoffman, Eds., MIT Press, Cambridge, MA, 265-272.
   \url{https://www.rob-mcculloch.org}

Friedman, J.H. (1991)
   Multivariate adaptive regression splines.
        \emph{The Annals of Statistics}, \bold{19}, 1--67.
}
\section{Survival Curves}{
  On a fit to survival times - \code{\link{bart}} with \code{family = "aft"}, \code{"hazard"} or \code{"hazard.logistic"} - \code{type = "survival"} gives posterior draws of \eqn{S(t \mid x)}{S(t | x)}, the probability of surviving past time \eqn{t}. Any other fit refuses the type, and so do \code{fitted} and \code{residuals}.

  \code{predict(object, newdata, type = "survival", times = )} gives the curves at new rows, and with no \code{newdata} those of the training subjects. \code{extract(object, type = "survival", times = )} gives those of the training subjects too, and with \code{sample = "test"} those of the test set the fit was given.

  \strong{Result.} An array of draws \eqn{\times}{x} times \eqn{\times}{x} subjects. With \code{combineChains = FALSE} the chains come first, as a margin of length 1 on a fit of one chain. The margin of the times is kept when there is one time. The result is draws: take means over them for a curve and quantiles for its credible band, as in \sQuote{Examples}.

  \strong{Rows.} The rows of \code{newdata} are subjects, one row for each. On a hazard fit this differs from every other \code{type}, for which \code{newdata} has one row for each subject and period, with a \code{period} column, and which gives results for those rows; for \code{type = "survival"} leave \code{period} out: each row then has a curve, and a column \code{period} is not used, which a warning says, unless the fit's own \code{offset()} term, \code{offset} argument or basis reads a variable of that name. Such a fit takes every row for a subject, so rows for each subject and period give it a curve for each of them. With no \code{newdata}, too, a hazard fit gives one curve for each subject, not one for each of its rows.

  \strong{An aft fit.} The model is \eqn{\log T = f(x) + \sigma \epsilon}{log T = f(x) + sigma epsilon} with \eqn{\epsilon \sim N(0, 1)}{epsilon ~ N(0, 1)}, so
  \deqn{S(t \mid x) = 1 - \Phi\left(\frac{\log t - f(x)}{\sigma}\right)}{S(t | x) = 1 - Phi((log(t) - f(x)) / sigma)}
  at each draw of \eqn{f(x)}, the offset included, and \eqn{\sigma}{sigma}. A heteroscedastic fit uses its own \eqn{s(x)} for \eqn{\sigma}{sigma}. The curves of the training and test subjects are read from the draws the fit stored. Those of \code{newdata} need \code{keepTrees = TRUE}.

  \strong{A hazard fit.} The curve is the product
  \deqn{S(t \mid x) = \prod_{k \,:\, \mathrm{periods}[k] \le t} (1 - h(k \mid x)),}{S(t | x) = prod_{k : periods[k] <= t} (1 - h(k | x)),}
  where \eqn{h(k \mid x) = g(f(x, k) + o)}{h(k | x) = g(f(x, k) + o)} is the hazard in period \eqn{k} through the fit's link \eqn{g}, and \eqn{o} is the subject's offset. A subject's training rows stop at its own event or censoring, so the trees are read again for the later periods, and the training subjects need \code{keepTrees = TRUE} as \code{newdata} does. It is \code{\link{bart}}'s default for these fits. The test subjects have every period stored and need no trees.

  \strong{Offsets.} At \code{newdata} an \code{offset} acts as for the other types: a single value or one per row, added to the fit's \code{offset()} terms and \code{offset} argument evaluated there. Without \code{newdata} it replaces the fit's own at the subjects asked for, one value or one per subject. \code{extract} takes an \code{offset} for this type alone, and it then replaces that of the training or the test subjects, whichever \code{sample} names. On a hazard fit a subject's offset applies in every period. A subject with a missing value in its offset is answered by \code{na.action}, which \code{extract} also takes for this type alone, as a row of \code{newdata} with a missing value is; see \sQuote{At Prediction} in \code{\link{na.keepPredictors}}.

  \strong{Bases.} A hazard fit of several forests takes \code{bases} in \code{predict}, one value per subject, which applies in every period; for the other types it is one value per row of \code{newdata}. The training subjects keep their own when it is left out. \code{extract} takes no \code{bases}. The curves read the trees again, so they are an error once \code{$setForestBasis} was called on the fit's sampler.

  \code{weights}, \code{ci.level} and \code{forest} are refused with this type.
}
\section{Calling \code{extract}}{
  Call it as \code{dbarts::extract}. Other packages export a function named
  \code{extract}: \pkg{rstan}, \pkg{tidyr}, \pkg{terra}, \pkg{raster},
  \pkg{magrittr} and \pkg{R.utils}. Whichever is attached last masks the
  others, so a bare \code{extract(fit, ...)} may reach the wrong one.
  \pkg{stan4bart} and \pkg{bartCause} export this same function.
}

\author{
Hugh Chipman: \email{hugh.chipman@gmail.com},
Robert McCulloch: \email{robert.mcculloch1@gmail.com},
Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
\code{\link{bart}} for the formula-first interface, further response families, and formula-term multi-forest models.

\code{\linkS4class{dbartsSampler}}'s \code{$predictForests} for the same per-forest replay from a mutable sampler, which is what \code{predict(type = "forest")} reads and what \code{extract(type = "forest")} reports in sample.

\code{\link{pdbart}}

\code{\link{dbarts-embedding}} and \code{vignette("dbarts-as-a-component", package = "dbarts")} for
using BART as one block of a sampler you write, rather than as the whole fit: these functions own
their own MCMC loop, while \code{\link{dbarts}} returns a
\code{\linkS4class{dbartsSampler}} that runs one sweep at a time.
}
\examples{
## simulate data (example from Friedman MARS paper)
## y = f(x) + epsilon , epsilon ~ N(0, sigma)
## x consists of 10 variables, only first 5 matter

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

## run BART
set.seed(99)
bartFit <- bartBT(x, y)

plot(bartFit)

## compare BART fit to linear matter and truth = Ey
lmFit <- lm(y ~ ., data.frame(x, y))

fitmat <- cbind(y, Ey, lmFit$fitted, bartFit$yhat.train.mean)
colnames(fitmat) <- c('y', 'Ey', 'lm', 'bart')
print(cor(fitmat))

## fit with missing predictor values: every split rule learns a
## direction for NAs (MIA, always on; no argument selects it)
set.seed(1)
n <- 60L
x.na <- matrix(runif(n * 2), n, 2)
x.na[1:5, 1] <- NA
y.na <- x.na[,2] + rnorm(n, 0, 0.3)
y.na[is.na(x.na[,1])] <- y.na[is.na(x.na[,1])] + 2
fit.na <- dbarts(y.na ~ x.na, control = dbartsControl(
                   n.samples = 20L, n.burn = 20L, n.chains = 1L, n.threads = 1L),
                   n.trees = 20L)
samples.na <- fit.na$run()

## recipe: between-draws row subsetting on a latent family (e.g. principal
## stratification or mediation, where an outer Gibbs step redraws which rows
## belong to a stratum every iteration). $setActiveRows changes which rows
## are "in" the model from one run() to the next, without rebuilding the
## sampler and without losing any row's fitted value; see the "active" entry
## of \link{dbartsSampler-class} for the full semantics. Unlike zero case
## weights (gaussian, probit, ordinal and nbinom only), this also reaches
## logistic and aft samplers - and an emptied stratum is a legal all-zeros mask
## rather than a case the caller must special-case and skip.
set.seed(3)
n <- 120L
x.strat <- matrix(runif(n * 2), n, 2)
y.strat <- rbinom(n, 1L, plogis(2 * x.strat[,1] - 1))
sampler.strat <- dbarts(x.strat, y.strat, family = "probit",
                        control = dbartsControl(n.chains = 1L, n.threads = 1L,
                                                updateState = FALSE),
                        n.trees = 20L)

stratum <- rbinom(n, 1L, 0.6)  # this iteration's stratum membership
sampler.strat$setActiveRows(stratum)
draws.strat <- sampler.strat$run(20L, 20L)

## the next outer iteration redraws the stratum; even a stratum that empties
## out is accepted and runs, rather than needing to be skipped
stratum <- rep(0, n)
sampler.strat$setActiveRows(stratum)
draws.empty <- sampler.strat$run(0L, 5L)

## survival curves from a fit to right-censored times
set.seed(42)
n <- 100L
x.surv <- matrix(runif(n * 2L), n, 2L)
eventTime <- exp(x.surv[, 1L] + 0.5 * rnorm(n))
censorTime <- exp(x.surv[, 1L] + 0.25 + 0.5 * rnorm(n))
status <- as.numeric(eventTime <= censorTime)
observedTime <- pmin(eventTime, censorTime)

fit.surv <- bart(x.surv, cbind(observedTime, status), family = "aft",
                 n.trees = 25L, n.burn = 50L, n.samples = 100L,
                 n.chains = 1L, n.threads = 1L, keepTrees = TRUE,
                 verbose = FALSE)

## at two new subjects: draws x times x subjects
x.new <- rbind(c(0.2, 0.5), c(0.8, 0.5))
surv <- predict(fit.surv, x.new, type = "survival", times = c(0.5, 1, 2))
dim(surv)

## posterior-mean curve and 90\% band of the first of them
apply(surv[, , 1L], 2L, mean)
apply(surv[, , 1L], 2L, quantile, probs = c(0.05, 0.95))

## the training subjects, from the draws the fit stored
dim(extract(fit.surv, type = "survival", times = c(0.5, 1, 2)))
}
\keyword{nonparametric}
\keyword{tree}
\keyword{regression}
\keyword{nonlinear}
