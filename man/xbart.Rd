\name{xbart}
\alias{xbart}
\title{Crossvalidation For Bayesian Additive Regression Trees}
\description{
  Fits the BART model against varying \code{k} (or \code{sd}), \code{power}, \code{base}, and \code{n.trees} parameters using \eqn{K}-fold or repeated random subsampling crossvalidation, sharing burn-in between parameter settings. Results are returned as an array of evaluations of a loss function on the held-out sets.
}
\usage{
xbart(
    formula, data, subset, weights, offset, verbose = FALSE, n.samples = 200L,
    method = c("k-fold", "random subsample"), n.test = c(5, 0.2),
    n.reps = 40L, n.burn = c(200L, 150L),
    loss = c("rmse", "log", "mcr"), n.threads = defaultNumThreads(),
    n.trees = 75L, k = NULL, sd = NULL, power = 2, base = 0.95,
    split.probs = NULL, drop = TRUE,
    sigest = NULL,
    seed = NULL,
    factors = c("categorical", "indicators"),
    family = c("auto", "gaussian", "probit", "logistic"),
    weights.type = NULL,
    leaf.prior = NULL, monotone = NULL,
    n.cuts = 100L, useQuantiles = FALSE, n.thin = 1L,
    storage = c("double", "single"),
    parallel = getOption("dbarts.parallel", "auto"), cl = NULL,
    control = dbarts::dbartsControl(), sigma = NULL,
    na.action = dbarts::na.keepPredictors, \dots)
}
\arguments{
  \item{sigma}{
    The 0.9-x spelling of \code{sigest}, accepted for one release with a once-per-session warning and removed in dbarts 1.1-0. Supplying both is an error.
  }
  \item{\dots}{
    Not used for new code: the channel that lets a retired argument spelling (\code{resid.prior}, now \code{family = gaussian(sigma = )}, its one home, so writing it both ways is refused where the two disagree) reach a message naming its successor, instead of R's own \dQuote{unused argument} error. Any other name is refused. Removed in dbarts 1.1-0.
  }
  \item{control}{
    A \code{\link{dbartsControl}} object carrying the sampler and engine settings, including the ones \code{xbart} spells no flat name for: \code{categoricalExhaustiveCap}, \code{testFitParallelCutoff}, \code{predictParallelCutoff}, \code{sparseDensityThreshold}, \code{treeShift}, \code{rescaleTrees}, and the tree-move mixture \code{proposal.probs}. Precedence, one rule: a flat argument named in the call wins over the control's slot of the same name, and a slot the control speaks for - one its caller wrote, in its \code{dbartsControl()} call or by assigning the slot afterwards, whatever the value - wins over this function's default, while a slot it never spoke for leaves that default standing. The fields a sweep forces - \code{n.chains}, the control's own \code{n.threads}, \code{keepTrees}, \code{keepTrainingFits}, \code{updateState}, \code{verbose} - are applied after both, and \code{n.burn} and \code{n.threads} here are the sweep's own grid axis and worker count rather than the control fields of the same name. A control taken from a fit (\code{fit$fit$control}) or from a sampler (\code{sampler$control}) speaks for every run setting it holds but those a sweep forces, whichever function made it, and for nothing else: it sets no tree count, cut count or quantile rule for this fit, and one that differs from what the call takes draws a warning saying it is not used.
  }
  \item{formula}{
    An object of class \code{\link{formula}} following an analogous model description syntax as \code{\link{lm}}. For backwards compatibility, can also be the \code{\link{bartBT}} matrix \code{x.train}. See \code{\link{dbarts}}. A \code{dbartsData} object carrying \code{bases}, the data of a sampler of several forests, is cross-validated as a model of one forest, the bases left out, as \code{\link{dbarts}} reads it given no \code{forests}: \code{xbart} cross-validates single-forest models.
  }
  \item{data}{
    An optional data frame, list, or environment containing predictors to be used with the model. For backwards compatibility, can also be the \code{\link{bartBT}} vector \code{y.train}.
  }
  \item{subset}{
    An optional vector specifying a subset of observations to be used in the fitting process.
  }
  \item{weights}{
    An optional vector of weights to be used in the fitting process. For a gaussian response, BART fits a model with observations \eqn{y \mid x \sim N(f(x), \sigma^2 / w)}{y | x ~ N(f(x), \sigma^2 / w)}, where \eqn{f(x)} is the unknown function. Binary responses differ: a \code{"probit"} model does not support weights (a weighted probit has no tractable latent-variable form), except that weights identically 1 are treated as absent and weights all 0 and 1 name the rows in the data set, as in \code{\link{dbarts}}: a fold's training rows of weight 0 are out of its likelihood and its held-out rows of weight 0 out of its loss, as on every family, and the response of such a row that is neither 0 nor 1 is taken as 0, as in \code{\link{bart}}; a \code{"logistic"} model treats them as observation counts, whole or not, a 0 out of the likelihood (its Polya-Gamma latent for a count \eqn{w} takes at most about \eqn{w} unit draws, so a sweep's time can grow with the total count, and a count above \eqn{10^6}{1e6} is refused). A gaussian row of weight 0 takes no part in a fold's response scale or starting sigma: each fold reads the rows of positive weight among its training rows, and where those hold fewer than two distinct values of the response it reads every training row, one warning of class \code{dbartsScaleFallbackWarning} being raised for the whole call when that is so of all rows, and no warning for a fold alone, since the folds come from a random split: under \code{verbose} one line gives the number of (replication, fold) units that read every training row.
  }
  \item{offset}{
    An optional vector specifying an offset from 0 for the relationship between the underlying function, \eqn{f(x)}, and the response \eqn{y}. Useful for all three response families, though each applies it differently: for a gaussian response, \eqn{y = f(x) + \mathrm{offset} + \epsilon}{y = f(x) + offset + epsilon}, a fixed component of the mean (see \code{\link{dbarts}} for the interaction with BART's internal range-scaling); for binary responses it enters the link directly, \eqn{P(Y = 1 \mid X = x) = \Phi(f(x) + \mathrm{offset})}{P(Y = 1 | X = x) = \Phi(f(x) + offset)} for a \code{"probit"} fit and the analogous model on the logistic link for \code{"logistic"}.
  }
  \item{verbose}{
    A logical determining if additional output is printed to the console, including the one-line message \code{family = "auto"} prints, once per call, naming the family it resolves to.
  }
  \item{n.samples}{
    A positive integer, setting the number of posterior samples drawn for each fit of training data and used by the loss function.
  }
  \item{method}{
     Character string, either \code{"k-fold"} or \code{"random subsample"}.
   }
  \item{n.test}{
    For each fit, the test sample size or proportion. For method \code{"k-fold"}, is expected to be the number of folds, and in \eqn{[2, n]}. For method \code{"random subsample"}, can be a real number in \eqn{(0, 1)} or a positive integer in \eqn{(1, n)}. When a given as proportion, the number of test observations used is the proportion times the sample size rounded to the nearest integer.
  }
  \item{n.reps}{
    A positive integer setting the number of cross validation steps that will be taken. For \code{"k-fold"}, each replication corresponds to fitting each of the \eqn{K} folds in turn, while for \code{"random subsample"} a replication is a single fit.
  }
  \item{n.burn}{
    Unlike the single-scalar \code{n.burn} of \code{\link{dbarts}} and \code{bart}, here it is one or two non-negative integers, specifying 1) the burn-in when a chain is freshly started against a data split and 2) the burn-in when moving from one parameter setting to another over the same split. A longer vector is an error naming the argument rather than being silently truncated to its first two entries; dbarts 0.9-x read a third element as a per-replication burn-in, which no longer exists. Chains are never carried between data splits or folds - the held-out observations of one were training observations of the previous, so continuing a chain lets slowly-mixing settings score against data they have effectively seen.
  }
  \item{loss}{
    Either one of the pre-set loss functions as character-strings (the default is \code{"rmse"} for a continuous response and \code{"log"} for a binary one; \code{mcr} - misclassification rate for binary responses, \code{rmse} - root-mean-squared-error for continuous response), \code{log} - negative log-loss for binary response (\code{rmse} serves this purpose for continuous responses), a function, or a function-evaluation environment list-pair. A function keeps its own environment, so a closure reads what it captured; the list form calls the function from the given environment. Functions should have prototypes of the form \code{function(y.test, y.test.hat, weights)}, where \code{y.test} is the held out test subsample, \code{y.test.hat} is a matrix of dimension \code{length(y.test)} \eqn{\times}{*} \code{n.samples}, and \code{weights} are an optional vector of user-supplied weights. See examples.
  }
  \item{n.threads}{
    Every (replication, fold) pair is an independent unit of work, and for \code{n.threads > 1} the units are divided into approximately equal chunks and executed on that many parallel workers (see \code{parallel}). A \code{k}-fold run of a single replication therefore uses up to \code{k} workers. The default is the number of cores that \code{\link{guessNumCores}} finds, and one where the cores cannot be counted. It is no more than two under \command{R CMD check}, which sets the environment variable \env{_R_CHECK_LIMIT_CORES_}. A stated value is not capped, and a stated \code{NA} is refused. Warnings raised while fitting or scoring, including by a supplied \code{loss} function, are collected from every unit and signaled in the calling session once all units have finished, in unit order and each distinct warning once, so the same warnings are seen at any \code{n.threads}.
   }
   \item{parallel}{
    One of \code{"auto"}, \code{"fork"} or \code{"socket"}, and by default \code{getOption("dbarts.parallel", "auto")}. \code{"fork"} runs the workers as forked copies of the calling session, which is fast to start and shares the data; \code{"socket"} starts separate R sessions (a \code{\link[parallel]{makeCluster}} cluster) that each load dbarts from the library the calling session loaded it from and receive their own copy of the data, which costs roughly 80 MB per worker beyond the data itself. Where the calling session's dbarts came from no library, as after \code{pkgload::load_all}, sockets are not started: the units run in the calling session, with a warning. \code{"auto"} forks unless the platform is Windows, the session runs under RStudio or Positron, or R.app, in which case it uses sockets. \code{"fork"} is an error on Windows. Forking can hang or crash when the calling session has already used a library that is not fork-safe, such as a multithreaded BLAS; if so, set \code{parallel = "socket"} or \code{options(dbarts.parallel = "socket")}. Results do not depend on the kind of worker. Ignored when \code{cl} is given or only one worker is used.
  }
  \item{cl}{
    \code{NULL} or a cluster from the \code{parallel} package that the caller has already started, used instead of starting workers whatever \code{parallel} says. The units are divided into \code{min(n.threads, length(cl))} chunks, and \code{xbart} does not stop the cluster. The workers must load the same dbarts version as the calling session, since the work function is sent by reference and each worker runs its own installed dbarts. A one-node \code{cl}, like \code{n.threads = 1}, runs the units in the calling session.
  }
  \item{n.trees}{
     A vector of positive integers setting the BART hyperparameter for the number of trees in the sum-of-trees formulation. See \sQuote{Number of Trees} in \code{\link{bart}}. A written \code{NULL} is refused, saying to leave the argument out for its default.
   }
   \item{k}{
     The grid for the BART hyperparameter setting the leaf-mean prior standard deviation: a vector of positive real numbers, each a cell of its own, or a \code{\link{list}} whose entries are positive numbers and \code{k} hyperpriors (\code{\link{dbartsPriors}}), so that \code{k = list(1, 2, chi())} sweeps two fixed values against the modeled one. A modeled cell holds its hyperprior and DRAWS \code{k} every sweep, so its loss is computed under a shrinkage that moves within the fit rather than under a named value; it is labeled in the result by the constructor call that rebuilds it. If \code{NULL}, one cell is run at the default \code{\link{bart}} would fit for the response type: fixed 2 for a continuous response and \code{chi(1.5, 2)} for a binary one, or fixed 2 for either under a \code{monotone} constraint. A \code{k} carried by a supplied \code{leaf.prior} stands in for a missing argument. Fixed cells are always swept largest to smallest, with a modeled cell last, and the reported \code{k} axis is un-permuted back to the order given, so results do not depend on the order \code{k} is listed in; cells still warm-start off the previous one, so this is order-invariance, not an unbiased estimate for each cell taken alone. A written \code{NULL} is the argument left out.
   }
   \item{sd}{
     The same grid axis stated in absolute spreads instead, exclusive with \code{k}: a vector of leaf-prior sds on the family's scale (see \code{normal(sd = )} in \code{\link{dbartsPriors}}), or a \code{\link{list}} mixing them with priors on the sd (\code{invchi}, \code{halfcauchy}, \code{halft}). Each spread is held fixed across folds, where a \code{k} is relative to each fold's own training range; on a binary family, whose \code{k.scale} is a constant of the latent scale, a grid of fixed cells is the same sweep either way (\code{sd = k.scale / k}); a modeled cell is not, since \code{invchi(df, c)} starts its chain at the spread \code{c} where \code{chi(df, k.scale / c)} starts at \code{k.scale / 2}. Those starts are the first cell's: each later cell of the warm sweep starts at the spread the previous cell ended on, whichever of \code{k} and \code{sd} the grid is stated in. A \code{k} inside \code{leaf.prior} beside an \code{sd} grid is refused, as an \code{sd} there is beside either grid. The cells are swept most shrunk first - the smallest sd - with the warm starts and unit parallelism the \code{k} grid has, and the result's axis is labeled \code{sd}.
   }
   \item{power}{
     A vector of positive real numbers, setting the BART hyperparameter for the tree prior's growth probability, given by \eqn{{base} / (1 + depth)^{power}}. A written \code{NULL} is refused, saying to leave the argument out for its default.
   }
   \item{base}{
     A vector of real numbers in \eqn{(0, 1)}, setting the BART hyperparameter for the tree prior's growth probability. A written \code{NULL} is refused, saying to leave the argument out for its default.
   }
   \item{split.probs}{
     Prior probabilities that a variable is used in a splitting rule, as in \code{\link{bart}}. A single value or \code{NULL} yields the uniform default; a named or unnamed vector assigns per-column probabilities; \code{num.vars} stands for the number of predictors; and \code{dart()} from \code{\link{dbartsPriors}} runs DART (Linero 2018) in every cell. Fixed for the whole crossvalidation, not part of the swept grid. \code{xbart} takes no \code{tree.prior}: \code{power} and \code{base} are grid axes, and given a \code{tree.prior} it refuses, naming the plain spelling.
   }
   \item{drop}{
     Logical, determining if dimensions with a single value are dropped from the result.
   }
   \item{sigest}{
     A positive numeric estimate of the residual standard deviation; one of \code{"auto"}, \code{"dense"} and \code{"sparse"}, naming how one is made; or a function that makes one. Each name gives the residual standard deviation of the linear regression of the response on the predictors, factors entering as indicator columns whatever the trees are given, and, where that regression leaves no residual degrees of freedom, counting each row once, not as often as its weight, under weights read as counts, the standard deviation of the response, less its offset where one is given, over the observations of positive weight, weighted as the regression is (\code{summary(lm(y ~ 1, weights = weights))$sigma}, \code{sd(y)} at unit weights; for weights read as counts, the standard deviation of the rows written out, or \code{sd(y)} over the observations of positive weight where the counts total at most 1, up to the rounding of their sum), which a line under \code{verbose} says, with no warning. \code{"auto"} is \code{lm}'s own routine (\code{"dense"}) for a matrix or a data frame and an exact sparse one (\code{"sparse"}) where the caller supplied a sparse-stored column. \code{NULL} (the default) is \code{"auto"}; an explicit \code{NA} is a missing value and is refused. The estimate is made separately for each fold on that fold's training rows, so no fold's prior reads its held-out responses; it is made on all rows once beforehand, to raise any refusal once, to print its lines under \code{verbose} and to settle the routine every fold runs, a fold taking its own response's standard deviation where all rows, or its own, leave no residual degrees of freedom; where all rows allow the regression and some folds' rows do not, one more line under \code{verbose} gives, for each standard deviation taken, the number of (replication, fold) units that took it. A function is called once for each fold in place of any of that, as \code{function(x, y, weights, offset)} or in \code{loss}'s list form with an environment, on the worker that runs the fold and so under what \code{loss} and \code{seed} say of workers and random numbers. \code{x} is the fold's training rows of the design \code{"auto"} would read, a numeric matrix or for a sparse \code{x} a \code{dgCMatrix}, built only if the function reads it; \code{y}, \code{weights} and \code{offset} are those rows', \code{NULL} where the call has none; the value must be one positive finite number. \code{function(x, y, weights, offset) sd(y)} skips an expensive estimate, and the alternatives \code{\link{dbarts}} lists for one can be written the same way. Every entry point spells this \code{sigest} - \code{xbart}, \code{\link{bartBT}}/\code{bart} and the sampler constructors \code{\link{dbarts}}/\code{dbartsSpec} alike; \code{sigma} is the retired 0.9-x spelling on \code{dbarts} and on \code{xbart} itself (\code{dbartsSpec} refuses it); a family object's own \code{sigma} is the prior this estimate calibrates, not the estimate. It is the estimate a \code{chisq} residual prior's quantile is calibrated against, so it stands beside \code{family = gaussian(sigma = chisq(df, quant))} and has nothing to calibrate beside \code{family = gaussian(sigma = fixed(value))}, which fixes the residual scale outright: no estimate is made there, by any rule, and a number that differs from the square root of \code{value}, or a function, is refused.
   }
   \item{seed}{
     Optional integer specifying the desired pRNG \link[=set.seed]{seed}. \code{NULL} (the default) means not given here and defers to a seed already sitting in \code{control}, if any; an \code{NA} is a missing value, as in \code{\link{set.seed}}: it reads as \code{NULL} for one release, with a once-per-session warning. From the seed in force, \code{xbart} draws a split seed for each replication and a seed for each sampler its units create - one per (replication, fold) unit at each distinct tree count - with \code{\link{sample.int}}, in one pass, under the caller's own \code{\link{RNGkind}}: a given seed therefore draws different values, and so gives different results, under a different kind. Each unit's sampler then takes its seed through \code{control}'s seed slot, exactly as \code{\link{bart}}'s own \code{seed} does, driving a dedicated generator that never reads R's stream, so results are reproducible at any \code{n.threads} for a given seed and \code{RNGkind}. A supplied \code{loss} function that draws random numbers draws on the worker running it, from that process's own default generator; at \code{n.threads} greater than 1 this makes the run not reproducible, whatever seed \code{xbart} itself is given. The caller's random stream is left untouched when a seed is given, and advanced only by that derivation when one is not; without a seed, \code{\link{set.seed}} beforehand suffices. See the Reproducibility section of \link{bart}.
   }
   \item{factors}{
     How factor columns in a data frame enter the model; as in \code{\link{dbarts}}.
   }
   \item{na.action}{
     A function that filters incomplete rows, as in \code{\link{dbarts}} and \code{\link{bart}}. The default \code{\link{na.keepPredictors}} drops rows with a missing response and keeps rows with a missing predictor, which the trees route; \code{na.omit} drops every incomplete row, so that the folds are cut from the rows a fit with the same \code{na.action} uses. Given beside a \code{\link{dbartsData}} object, it is ignored with a warning, as there.
   }
   \item{family}{
     The response model, resolved as in \code{\link{dbarts}}: \code{"auto"} fits gaussian models to continuous responses and probit models to those coded 0/1, \code{"gaussian"} forces a continuous fit, and \code{"probit"} and \code{"logistic"} require a 0/1 response, \code{family = binomial} or \code{"logistic"} also taking a binomial response, \code{cbind(successes, failures)}, as \code{\link{bart}} does. A two-level factor (its second level the success, as \code{\link{glm}} reads it) or logical response is detected and fit as probit, while a two-value character response is refused, as its sort order, which depends on the locale, would otherwise pick the success: the message gives the \code{factor()} call that says which value it is; a factor with three or more levels is an error, as \code{xbart} does not cross-validate the multinomial model, and neither is another matrix response (per-category counts or a (time, status) pair), which is refused naming \code{bart}. A survival response - a \code{Surv} object or two-column \code{(time, status)} pair, on \code{formula} or as \code{data} directly - is likewise an error naming \code{bart}/\code{dbarts} with \code{family = "aft"}/\code{"hazard"}: \code{xbart} does not cross-validate a survival model. The built-in binary losses transform test predictions through the family's link. This vocabulary is narrower than \code{\link{bart}}'s by design - \code{xbart} cross-validates a single scalar loss per fold, which the own-class families' K-forest or two-part fits have no single counterpart of; the wider family set lives on \code{bart}. Base R family objects map as \code{\link{glm}} takes them (\code{binomial} is the logit link, so \code{family = binomial} is \code{"logistic"}, not probit) and the rest are refused; see \code{\link{dbartsFamilies}}.
   }
   \item{weights.type}{
     How \code{weights} are read, as in \code{\link{dbarts}}: \code{NULL} (the default) is precision on a gaussian fit and frequency on a probit or logistic one, \code{"precision"} is refused on those two, and \code{"frequency"} on a gaussian fit reads a row of weight \eqn{w} as \eqn{w} identical observations, each fold's starting sigma being the residual sd of the regression on its training rows written out that many times.
   }
   \item{leaf.prior}{
     An optional expression of the form \code{normal(k)} or \code{linear(columns, k)} selecting the leaf model, as in \code{\link{dbarts}}. The default fits constant leaves. A \code{k} given inside the prior stands in for a missing \code{k} argument; the \code{k} argument otherwise drives the crossvalidation grid as usual. Each fold centers and scales a \code{linear} leaf's covariates over its own training rows of positive weight, as a fit on those rows would. Where those rows hold fewer than two distinct values of a gaussian response, the fold reads its response's scale and the covariates over every training row; otherwise a fold whose such rows hold one value of a covariate, or values whose spread about their center is under 64 times machine precision of their size, refuses the call. A written \code{NULL} is the argument left out.

     A named \code{sd} inside the prior (\code{normal(sd = )}, and likewise for \code{linear}) stands in for a missing \code{sd} argument, as a one-cell \code{sd} axis. Beside a \code{k} or \code{sd} grid it is refused, since both would state the spread: name the spreads in the \code{sd} grid. Two calls with the same \code{seed} use the same folds whatever their spreads, so one call per \code{sd} reproduces each cell a grid's fresh start would.
   }
   \item{monotone}{
     Optional per-predictor monotonicity constraints, in the forms \code{\link{bart}}'s \code{monotone} takes: directions by name or by position, or a \code{\link{monotone}} specification, which also names the prior. The constraint holds in every fit, whatever the cell of the grid and the fold; it is not part of the grid. To choose settings for a constrained fit, give the constraint here too: with two or more constrained predictors the best \code{n.trees} and \code{k} can differ from the best without it. Under a constraint \code{k} is fixed, at 2 unless numbers are given, and a \code{k} or \code{sd} grid with a hyperprior in it is an error, as is a \code{linear} leaf prior. A constrained cross-validation takes longer: in simulations with 5 predictors, about 1.6 times as long with 1 of them constrained and 9 to 12 times with all 5. \code{NULL} (the default) is no constraint.
   }
   \item{n.cuts}{
     The number of decision rules used for each predictor, as \code{\link{bart}}'s \code{n.cuts} reads: one positive integer for every column, one per column, or by column or term name with \code{.default} for the rest. A \code{\link{dbartsData}} object given as \code{formula} keeps its own, and a grid it carries, its \code{cutPoints}, is the one every fold takes, as \code{\link{dbarts}} takes it; stating \code{n.cuts} or \code{useQuantiles} derives the grid again.
   }
   \item{useQuantiles}{
     Logical; as in \code{\link{bart}}, determines whether decision rules are placed at the empirical quantiles of each predictor's values rather than spaced uniformly through its range. Either way a fold takes the full data's rules and their weights, so on a predictor with fewer distinct values than \code{n.cuts} it holds a rule between held-out values as well.
   }
   \item{n.thin}{
     A positive integer; as in \code{\link{dbartsControl}}, thins each cell's chain against serial correlation. \code{n.samples} are still returned regardless.
   }
   \item{storage}{
     The precision in which each fit keeps its running residual, \code{"double"} (the default) or \code{"single"}; see \code{\link{dbartsControl}}'s \code{storage}. \code{"single"} is supported only for continuous responses with constant leaves and no \code{monotone} constraint, and changes the losses slightly.
   }
}
\details{
  A fit in which every predictor holds one value on the rows kept, those of weight 0 left out, with no forest having a basis, is refused, naming the columns, as by \code{\link{bart}}.

  Crossvalidates \code{n.reps} replications against the crossproduct of given hyperparameter vectors \code{n.trees} \eqn{\times}{*} \code{k} \eqn{\times}{*} \code{power} \eqn{\times}{*} \code{base}. For each fit, either one fold is withheld as test data and \code{n.test - 1} folds are used as training data or \code{n * n.test} observations are withheld as test data and \code{n * (1 - n.test)} used as training. A replication corresponds to fitting all \eqn{K} folds in \code{"k-fold"} crossvalidation or a single fit with \code{"random subsample"}. The training data is used to fit a model and make predictions on the test data which are used together with the test data itself to evaluate the \code{loss} function.

  \code{loss} functions are either the default of average negative log-loss for binary outcomes and root-mean-squared error for continuous outcomes, misclassification rates for binary outcomes, or a \code{function} with arguments \code{y.test}, \code{y.test.hat} and \code{weights}. \code{y.test.hat} is of dimensions equal to \code{length(y.test)} \eqn{\times}{*} \code{n.samples}, on the latent scale for binary outcomes. For a binary outcome the built-in \code{"rmse"} compares the response with the posterior mean probability (the link applied to each draw, then averaged), as \code{"log"} and \code{"mcr"} do, while a supplied function receives the latent draws. A third option is to pass a list of \code{list(function, evaluationEnvironment)}, so as to provide default bindings. The binary losses \code{"log"} and \code{"mcr"} cannot apply to continuous responses. On a binomial response a row is read as its trials: \code{y.test} is its observed proportion \eqn{k / n}{k / n} (0 at a row of no trials), \code{weights} are its trials times its weight, and the built-in losses read each row so weighted, \code{"log"} as \eqn{-[y \log p + (1 - y) \log(1 - p)]}{-[y log p + (1 - y) log(1 - p)]} and \code{"mcr"} as the share of the row's trials on the wrong side of 0.5, which is what both losses give on the rows written out one trial each; \code{"rmse"} compares the proportion with the probability, a row weighted by its trials, and on the rows written out would add a term that depends on the data alone. A supplied function receives the same \code{y.test} and \code{weights}, and the latent draws.

}
\value{
  An array with up to six dimensions, in order \code{rep} (length \code{n.reps}), \code{n.trees}, \code{k} (or \code{sd}), \code{power}, \code{base}, and \code{loss}. \code{rep} is always present. \code{n.trees}, \code{k}, \code{power}, and \code{base} are each omitted when \code{drop} is \code{TRUE} and the corresponding grid has length 1; with \code{drop = FALSE} they are always present, an absent \code{k} included, whose single cell is then named for the default it ran at. The trailing \code{loss} dimension, sized to however many values a single call to \code{loss} returns, is present only when that count is greater than one - independent of \code{drop} entirely; the default losses and an ordinary scalar-returning custom \code{loss} never contribute it. When none of the above survive, the result collapses to a plain vector of length \code{n.reps}. When the result remains an array, its \code{dimnames} name the swept values on each surviving hyperparameter axis - exact integer labels for \code{n.trees}, values rounded to 2 significant digits for the double-valued \code{k}/\code{power}/\code{base} axes, and the constructor call for a modeled \code{k} cell; the \code{loss} axis, when present, carries no per-slot names, and neither does \code{rep}.

  For method \code{"k-fold"}, each element is an average across the \eqn{K} fits. For \code{"random subsample"}, each element represents a single fit.

  The result is a bare array with no class, so the fit generics - \code{predict}, \code{extract}, \code{fitted}, \code{residuals} - do not apply to it; it is a table of losses, not a fit.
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

mad <- function(y.test, y.test.hat, weights) {
    # note, weights are ignored
    mean(abs(y.test - apply(y.test.hat, 1L, mean)))
}



## low iteration numbers to to run quickly
xval <- xbart(x, y, n.samples = 15L, n.reps = 4L, n.burn = c(10L, 3L),
              n.trees = c(5L, 7L),
              k = c(1, 2, 4),
              power = c(1.5, 2),
              base = c(0.75, 0.8, 0.95), n.threads = 1L,
              loss = mad)
}
\keyword{nonparametric}
\keyword{tree}
\keyword{regression}
\keyword{crossvalidation}

