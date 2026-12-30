\name{dbartsControl}
\alias{dbartsControl}
\alias{show,dbartsControl-method}
\title{Discrete Bayesian Additive Regression Trees Sampler Control}
\description{
  Convenience function to create a control object for use with a \code{\link{dbarts}} sampler.

  Every integer-valued argument here (\code{n.samples}, \code{n.cuts}, \code{n.burn}, \code{n.trees}, \code{n.chains}, \code{n.threads}, \code{n.thin}, \code{printEvery}, \code{printCutoffs}, \code{categoricalExhaustiveCap}, \code{testFitParallelCutoff}, \code{predictParallelCutoff}, \code{n.perturb.cuts}, \code{seed}) refuses a fractional double, naming the argument, rather than silently truncating it - the same whole-number rule every other count formal in the package follows, since it too is coerced through this construction.
}
\usage{
dbartsControl(
    verbose = FALSE, keepTrainingFits = TRUE, keepFits = TRUE,
    keepForestFits = TRUE,
    useQuantiles = NULL,
    treeShift = c("auto", "always", "never"),
    rescaleTrees = TRUE,
    keepTrees = FALSE, storage = c("double", "single"),
    n.samples = NULL,
    n.cuts = NULL, n.burn = 200L, n.trees = NULL, n.chains = 4L,
    n.threads = defaultNumThreads(n.chains), n.thin = 1L, printEvery = 100L,
    printCutoffs = 0L,
    categoricalExhaustiveCap = 10L, testFitParallelCutoff = 65536L,
    predictParallelCutoff = 50000L, sparseDensityThreshold = 0.2,
    proposal.probs = c(
        birth_death = 0.6, swap = 0, change = 0.4, perturb = 0,
        rule_gibbs = 0, birth = 0.5),
    n.perturb.cuts = 1L,
    seed = NULL, updateState = TRUE, freshLatentsAfterChange = TRUE, \dots)
}
\arguments{
  \item{\dots}{
    Not used for new code: the channel that lets a retired argument spelling reach a message naming its successor, instead of R's own \dQuote{unused argument} error. Any other name is refused. Removed in dbarts 1.1-0.
  }
   \item{verbose}{
     Logical controlling sampler output to console.
   }
   \item{keepTrainingFits}{
     Logical controlling whether or not training fits are returned when the sampler runs, each forest's in a model of several forests included. These are always computed as part of the fitting procedure, so disabling will not substantially impact running time.
   }
   \item{keepFits}{
     Logical controlling whether every per-observation channel - training fits, test fits, the heteroscedastic variance surface, and per-forest fits - is returned when the sampler runs; \code{keepTrainingFits} is the narrower, longstanding switch over the training channel alone, unaffected by this one. \code{FALSE} keeps none of them: a per-draw \code{callback} (see \code{\link{bart}} and \code{\link[=dbartsSampler-class]{run}}) gets the ones it names as each draw is produced, without the run ever materializing the full array, and test rows are not predicted unless the callback names \code{"test"}; variable counts and the scalar channels (\code{sigma}, \code{k}, ...) are kilobytes and are always kept, and \code{keepTrees} is the separate, unaffected recompute-from-saved-trees path. \code{FALSE} is the automatic default of \code{\link{bart}} (not \code{\link{dbarts}}) when \code{callback} is supplied and \code{keepFits} is not itself named. \strong{Three warnings apply to \code{callback}}: a callback that crashes takes down the whole R session with no condition to catch; an interrupt cannot land while a call is running, so a callback that blocks hangs the session; and \code{keepFits = FALSE} means the sampler's \code{run()} returns those channels as \code{NULL} (present in the returned list, holding nothing) rather than omitting them - \code{\link{bart}}'s packaged fit instead OMITS them outright, and its \code{plot}/\code{extract}/\code{fitted}/\code{residuals}/\code{predict} name \code{keepFits} in the resulting error rather than failing on a bare \code{NULL}. On a \code{family = "hazard"}/\code{"hazard.probit"}/\code{"hazard.logistic"} fit, a per-draw \code{callback}'s draw struct counts person-period-EXPANDED rows, not subjects - the mapping back to (subject, period) is done in R and is not available to the callback.
   }
   \item{keepForestFits}{
     Logical controlling whether a sampler of several forests returns each forest's own fits when it runs, \code{forestFits} at the training rows and \code{forestFits.test} at the test rows, beside their sum. Of these, \code{keepTrainingFits = FALSE} still drops the first and \code{keepFits = FALSE} both. It changes nothing on a sampler of one forest. \sQuote{Memory} in \code{\link{dbarts-package}} has a table of what each switch drops.
   }
   \item{useQuantiles}{
     Deprecated: the rule belongs to the data, stated as \code{useQuantiles} on \code{\link{dbarts}} and \code{\link{dbartsData}}. A value written here is read, after a warning once per session naming where to state it, and the argument is removed in dbarts 1.1-0. The slot is a copy: a sampler writes it with the rule its data object holds, so reading it gives the rule the sampler runs. A rule on a control taken from a fit is not the next fit's, and one that differs from what a call takes draws a warning on every call saying it is not used. Logical to determine if the empirical quantiles of the columns of predictors should be used to determine the tree decision rules. If \code{FALSE}, the rules are spaced uniformly throughout the range of covariate values, except that a numeric predictor with fewer distinct values than \code{n.cuts} gets one rule half-way between each pair of neighboring values, chosen in proportion to the gap's width. If \code{TRUE}, a numeric predictor's rules lie half-way between its sorted, distinct, finite values: at every such point when there are no more than \code{n.cuts} of them, and otherwise at \code{n.cuts} of them spread evenly over the whole column. See \code{\link{bartBT}}'s \sQuote{Decision Rules} details.
   }
   \item{treeShift}{
     A string, one of \code{"auto"} (the default), \code{"always"} or \code{"never"}, for an extra Gibbs step per sampler iteration, taken before the trees are updated: a constant is added to every occupied leaf of each tree, with the constants summing to zero over the trees. The sum-of-trees function is therefore unchanged - the fits, the residual variance and any latent variables see exactly the state they would have - while the individual leaf values move, which can improve mixing where the ensemble's overall level is split among many trees. The shift is drawn from its exact conditional distribution, so the posterior being sampled is the same either way. Three values: \code{"always"} takes the step every iteration, \code{"never"} never takes it, and \code{"auto"} (the default) takes it for a forest exactly when that forest's tree structures are frozen - every structural element of \code{proposal.probs} zero - where the leaf values are the only thing left moving. The decision is made afresh each iteration, so a mixture frozen with \code{$setControl} part way through a run switches the step on from there. Where structure is being proposed the default takes no step and draws exactly the values it drew in previous versions. Applies to forests with the default constant leaves (including the monotone constraint and every binary, count, or survival family built on them); linear leaves and the heteroscedastic variance forest ignore it. It is the value of every forest that states none of its own (\code{\link{forest}}), and \code{\link[=dbartsSampler-class]{setControl}} accepts a changed value between runs, installing it on those forests.
   }
   \item{rescaleTrees}{
     Logical. A binary fit that draws \code{k} takes a step that multiplies every leaf of every tree by one factor and divides \code{k} by it: under the probit link every iteration, under the logistic link in about a quarter of them. This covers \code{\link{bart}}, \code{\link{dbarts}} and \code{\link{xbart}} with \code{family = "probit"} or \code{"logistic"}, the probit and logistic hazards, binomial counts, a binary \code{\link{rbart_vi}} fit, and the binary fits of \pkg{bartCause}. The factor is drawn from its exact conditional distribution, so the posterior being sampled is the same either way; the step changes how fast the chain gets there, because \code{k} and the leaf values are tied together and move slowly one at a time. \code{TRUE} (the default) takes the step. \code{FALSE} leaves it out: each iteration is a little faster (typically 0 to 11 percent in the cases measured) and the draws differ, but \code{k} mixes more slowly, so intervals from a run of the same length can be less accurate. In a model of several forests the step acts on all the forests with no \code{basis} that share \code{k} together, as one step; a forest with a \code{basis} and the variance forest never take it. The setting is the whole sampler's, so \code{\link{forest}} takes no such argument. A fit the step does not reach ignores this setting without a message, as \code{treeShift} does: gaussian and other responses, a held \code{k}, a fit with linear or monotone leaves, and a fit under the logistic link whose \code{k} prior has an infinite scale. \code{\link[=dbartsSampler-class]{setControl}} accepts a changed value between runs, taking effect from the next iteration.
   }
   \item{keepTrees}{
     A sampler saved to disk and reloaded needs its state stored first, with \code{storeState()}; \code{predict} on a sampler reloaded without it refuses, naming \code{storeState()} (see \code{\link{dbartsSampler-class}}'s \sQuote{Saving} section). A logical that determines whether or not trees are cached as they are sampled. In all cases, the current state of the sampler is stored as a single set of \code{n.trees}. When \code{keepTrees} is \code{TRUE}, a set of \code{n.trees * n.samples} trees are set aside and populated as the sampler runs. If the sampler is stopped and restarted, samples proceed from the previously stored tree, looping over if necessary. The store costs about 24 bytes per node per tree per draw per chain - 23 MB per chain at 200 trees, 500 draws, and the eight nodes a tree averages at large \eqn{n}{n} - and does not grow with the number of observations.
   }
   \item{storage}{
     The precision in which a fit keeps its running residual: \code{"double"} (the default) or \code{"single"}, which takes half the memory for the residual. Leaf draws and sums stay in double precision. Use \code{"double"} unless the data have about a million observations. There, with two or more chains running at the same time (see \code{n.threads}), \code{"single"} can make a fit about 1.3 times as fast; with one chain, up to about 1.15 times. The gain depends on the machine: on Apple silicon it was about 1.1 times with four chains and at most 3 percent with one or two. At 100,000 observations or fewer expect no gain, and on some machines a fit is up to about 15 percent slower. \code{"single"} changes the sampled values slightly. It is supported only for continuous responses with the default constant leaves and no \code{\link{monotone}} constraint; other models signal an error. Fixed when the sampler is created.
   }
   \item{n.samples}{
     A non-negative integer giving the default number of samples to return each time the sampler is run; \code{NULL} (the default) means not set, and an explicit \code{NA} reads as \code{NULL} for one release, with a once-per-session warning. Generally specified by \code{\link{dbarts}} instead, and can be overridden on a per-use basis whenever the sampler is \code{\link[=dbartsSampler-class]{run}}. This is a per-\code{run()} RETURN count, unaffected by \code{n.thin} - unlike \code{\link{bart}}'s (and \code{\link{bartBT}}'s \code{ndpost}) same-named argument, which is a one-shot sweep budget divided by thinning; see \code{bart}'s \code{n.samples} item for the full boundary. A count a control given to \code{bart} states is kept draws, which \code{bart} does not divide by \code{n.thin}; one it leaves out takes \code{bart}'s default, divided by \code{n.thin}. \code{printEvery} counts kept draws too. \code{0} is accepted here (and by \code{\link{dbarts}}) - a sampler meant to be driven by an outer sampler's own \code{run()} calls rather than this one's; \code{bart} and \code{xbart} both return posterior draws and refuse a thinned-to-zero budget instead.
   }
   \item{n.cuts}{
     Deprecated: the cut count belongs to the data, stated as \code{n.cuts} on \code{\link{dbarts}} and \code{\link{dbartsData}}. A value written here is read, after a warning once per session naming where to state it, and the argument is removed in dbarts 1.1-0. A control holds the count only until a fit takes it, and a sampler's control has none: \code{control@n.cuts} is \code{NULL} on a control no one wrote a count to. A positive integer or integer vector giving the number of decision rules to be used for each given predictor, read as \code{\link{bart}}'s \code{n.cuts} is: one number for every column, one per column, or by column or term name with \code{.default} for the rest, anything else being refused when the sampler is built. If for any predictor more values are specified than are coherent, fewer are used: a cut point is held once, so a predictor whose range is too narrow to hold that many distinct equally spaced points gets fewer, and a constant predictor gets one. It does not reach a factor predictor of either kind: an unordered factor splits on level subsets and an ordered one at its declared level midpoints, a factor's grid following its level table rather than a count. See the \sQuote{Decision Rules} section of \code{\link{bartBT}} for how the rules themselves are placed.
   }
   \item{n.burn}{
     A non-negative integer determining how many samples, if any, are thrown away at the beginning of a run of the sampler.
   }
   \item{n.trees}{
     Deprecated: the number of trees belongs to the model, stated as \code{n.trees} on \code{\link{dbarts}}, \code{\link{dbartsSpec}} and \code{\link{bart}}, or on a \code{\link{forest}}. A count written here is read, after a warning once per session naming where to state it, and the argument is removed in dbarts 1.1-0; beside a forest that states its own count it is refused, and where every forest has a \code{basis} it has no forest to belong to and is refused. The slot is a copy: a sampler writes it with the count at the fitting function's level, the \code{n.trees} the call gave, which the forests with no \code{basis} that state no count split (a forest that states its own count sits outside it), so a model of \code{n.trees = 75} beside \code{forest(x1, n.trees = 10)} and two forests that state none reads 75 and runs 10, 38 and 37 trees. It is \code{NA} wherever the call's count reaches no forest, every forest with no \code{basis} stating its own or every forest having a \code{basis}; a model of one forest reads that forest's count. A carried \code{NA} is no count and draws no not-used warning. A control taken from a fit sets no count for the next one, and a count it carries that differs from what the call takes draws a warning on every call saying it is not used. A written \code{NULL} is the argument left out, and a fresh control states none.
   }
   \item{n.chains}{
     A positive integer detailing the number of independent chains for the sampler to use.
   }
   \item{n.threads}{
     A positive integer giving a total thread budget, distinct from \code{n.chains}: chains run in parallel across it, but tree sampling itself uses at most one thread per chain, so within-chain parallelism is not shipped and a budget above \code{n.chains} buys the sampler's own sweep nothing - it was built and measured (best case about 3 percent faster at four threads on one chain, and slower than serial at two and at eight) and closed rather than shipped. The surplus is not wasted outright: it still feeds the test-fit pool, used at or above \code{testFitParallelCutoff} test rows, and \code{\link[=dbartsSampler-class]{predict}}'s own fan-out. Defaults to the number of cores that \code{\link{guessNumCores}} finds, or to \code{n.chains} if that is smaller, and to one where the cores cannot be counted. It is no more than two under \command{R CMD check}, which sets the environment variable \env{_R_CHECK_LIMIT_CORES_}. A stated \code{NA} is refused; a larger, explicit budget is accepted, and \code{\link{dbarts}} and \code{\link{bart}} warn once per fit, naming both counts, that the excess goes unused for sampling.
   }
   \item{n.thin}{
     A positive integer determining how many iterations the MCMC chain should jump on the decision trees alone before recording a sample. Serves to \dQuote{thin} the samples against serial correlation. \code{n.samples} are returned regardless of the value of \code{n.thin}.
   }
   \item{printEvery}{
     If \code{verbose} is \code{TRUE}, every \code{printEvery} potential samples (after thinning) will issue a verbal statement. Must be a positive integer.
   }
   \item{printCutoffs}{
     A non-negative integer specifying how many of the decision rules for a variable are printed in verbose mode.
   }
   \item{categoricalExhaustiveCap}{
     A positive integer of at least 2 and at most 30 giving the number of categories PRESENT at a node up to which the grow-from-root scan (\code{\link[=dbartsSampler-class]{growFromRoot}}, and \code{\link{bart}}'s \code{n.grow.sweeps}) scores every balanced partition of them, \eqn{2^{P-1} - 1}{2^(P-1) - 1} candidates. Above it the scan scores the \eqn{P - 1}{P - 1} sorted prefixes instead. This is the one setting here that changes the draws: the proposal family above the cap is a different one. Raising it is affordable in a narrow band and never beyond - the candidate set doubles per level - and cost is not what it protects at its default, where enumerating 511 candidates measures the same as emitting 11 prefixes, the per-proposal cost being the histogram over node members that precedes the enumeration. The Metropolis-Hastings birth move draws its categorical rules from the prior and never enumerates, so this reaches only the grow-from-root path. Fixed when the sampler is created.
   }
   \item{testFitParallelCutoff}{
     A positive integer giving the number of test rows at or above which a chain fits its test matrix across its share of the thread budget instead of on its own thread. Time only: the two paths compute in the same order and return bit-for-bit the same fits. The default sits past the measured crossover on the machine it was measured on - four threads win 1.54 times at 65536 rows and 2.97 times at 262144, while the serial path already costs 16.5 msec per iteration at 32768 - so a caller with large test sets and threads to spare may lower it. Requires \code{n.threads} above \code{n.chains}; with no surplus budget no chain has a pool to route into. Fixed when the sampler is created.
   }
   \item{predictParallelCutoff}{
     A positive integer giving the number of tree traversals (rows times trees times draws) at or above which \code{\link[=dbartsSampler-class]{predict}} spreads a replay over \code{n.threads} workers instead of running it inline. Time only: each worker owns its own output range and nothing is summed across workers, so a replay is identical however it is dealt out. The default is calibrated - the crossover measures between 3e4 and 1e5 traversals, the fan-out reaching 1.5 times at 1e5 and saturating near 3.5 times on four threads. Fixed when the sampler is created.
   }
   \item{sparseDensityThreshold}{
     A number in \eqn{[0, 1]}{[0, 1]} giving the nonzero fraction at or below which a column of a sparse (\code{dgCMatrix}) design is stored as a rank bitmap rather than as one code per row. Memory against time: at the default a rank-stored column costs about 38 percent of a sweep in decode and holds about 3.5 times less than the dense layout. The layout changes no draw: a fit is the same to the last bit either way. Which side of that trade is worth taking depends on the design and the machine, which is why it is a setting. Read once, when the sampler's data are built, and fixed thereafter: a change through \code{setControl} is refused by name rather than silently relayouting nothing.
   }
   \item{proposal.probs}{
    Named numeric vector, optionally specifying the proposal rules and their probabilities. Elements should be \code{"birth_death"}, \code{"swap"}, \code{"change"}, \code{"perturb"} and \code{"rule_gibbs"} to control tree structure proposals, and \code{"birth"} to give the relative frequency of birth/death in the \code{"birth_death"} step; every element must carry one of these names, and an unnamed vector or an unknown name is an error listing them. The five structural probabilities must sum to one. All five structural probabilities zero is the frozen mixture: no structural proposal is made, the tree structures stand where they are, and only the leaf values, \code{sigma} and the family's latents keep being drawn, which is how a fitted forest is re-sampled as a fixed basis. Under \code{\link{dbartsControl}}'s default \code{treeShift = "auto"} a frozen forest additionally takes the level-shifting Gibbs step each iteration, the leaf values then being the only thing left to move. An unnamed \code{"perturb"} or \code{"rule_gibbs"} is taken as zero and resolved before the rest; an unnamed \code{"swap"} is taken as zero, and a single remaining unnamed element takes the residual, so \code{c(birth_death = 0.7)} is birth/death 0.7, swap 0, change 0.3, perturb 0, rule_gibbs 0 and \code{c(birth_death = 0.5, change = 0.4)} is swap 0.1; naming only the zero-default moves \code{"swap"}, \code{"perturb"} and \code{"rule_gibbs"} leaves the birth/death-versus-change split undetermined and is an error. The default is \code{c(birth_death = 0.6, swap = 0, change = 0.4, perturb = 0, rule_gibbs = 0, birth = 0.5)}. A \code{"swap"} element exchanges a parent's split rule with a child's; it defaults to zero because at forests of 75 trees and more dropping it changed accuracy, coverage and mixing little in simulation (see NEWS), but with \code{n.trees = 1} it is the only move that rotates a rule up the tree, so single-tree fits should set it positive (0.1 was the historical default, and is \code{\link{bartBT}}'s). A \code{"perturb"} element displaces one node's split point by at most \code{n.perturb.cuts} cut positions, one by default, while keeping its variable and the tree's shape; it defaults to zero, and only ordinal (numeric) columns can be perturbed. A \code{"rule_gibbs"} element replaces one nog node's rule - a node whose two children are both leaves - with a draw from that rule's own full conditional over the available ordinal variables and their admissible cuts, so its acceptance is one; it defaults to zero, it acts only where the node's own rule is ordinal, and it is inert on an all-categorical design. A positive share that no forest taking it can use is refused: with \code{linear()} leaves, and where only a variance forest would take it. Unlike the four engine settings above, this one is not fixed at creation: \code{\link[=dbartsSampler-class]{setControl}} accepts a changed mixture between runs, installing it on every forest that states none of its own, on every sampler, DART fits, models of several forests and multinomial ones included - with the priors, as at creation, on a sampler whose \code{$setModel} takes a model - and a refused install rolls the stored control back. It is the mixture of every forest that states none of its own (\code{\link{forest}}, \code{\link{varianceForest}}).
   }
   \item{n.perturb.cuts}{
     The most cut positions a perturb proposal moves a split either way: a displacement is drawn uniformly from the cuts within that many positions of the current one, clipped to those the node's ancestors and descendants allow. A whole number from 1 to the cut cap of 65533, or \code{Inf}, the explicit window over the node's whole range; a finite value above the cap is refused, the message naming 65533 and \code{Inf} as the ways to ask for it. The setting is a maximum, and the window stops at the node's range, so a value under the cap that exceeds a predictor's own number of cuts is taken and means that whole range. The default, 1, is the window the perturb move has always used. It changes how the proposal moves, not the posterior it targets; acceptance falls as the window widens. Like \code{proposal.probs}, \code{\link[=dbartsSampler-class]{setControl}} accepts a changed value between runs, installing it with the mixture. It is the window of every forest that states none of its own (\code{\link{forest}}, \code{\link{varianceForest}}).
   }
   \item{seed}{
     Random number generator seed. \code{NULL} (the default) means not given here and resolves to the slot's unseeded value, which leaves the object unseeded. An explicit \code{NA} is a missing value and is refused. Every chain then runs its own generator; a seed given instead drives a dedicated generator that in turn hands each chain its own seed, leaving R's stream untouched. Seeded results do not depend on the thread count, and a single-chain run with a given seed reproduces the first chain of a multi-chain run with the same seed. Unseeded, chain generators are seeded from R's stream at creation, so \code{\link[=Random]{set.seed}} beforehand suffices for reproducibility; sampling itself never advances R's stream, though \code{copy()} of an unseeded sampler, and the first use of an unseeded sampler reloaded from a saved state, each draw fresh chain seeds from R's stream again. See the Reproducibility section of \link{bart} for the full picture.
   }
   \item{updateState}{
     Logical setting the default behavior for many \link[=dbartsSampler-class]{sampler} methods with regards to the immediate updating of the cached state of the object. A current, cached state is what \link[=save]{saving}/\link[=load]{loading} the sampler needs, and it is also the state a \code{setState} restores to undo a \code{setWeights} or other mutation (see \link{dbarts-embedding}).
   }
   \item{freshLatentsAfterChange}{
     Logical, for a \code{logistic}, \code{binomial} or \code{nbinom} \link[=dbartsSampler-class]{sampler} that your own code changes between sweeps. With \code{TRUE}, once such a change reaches any row, every later sweep draws all the latents fresh. With \code{FALSE}, only the rows a change reached are drawn fresh. The other rows are drawn by a step from their last latents, which is faster at large shapes. \sQuote{Changing data between sweeps} in \code{\link[=dbartsSampler-class]{dbartsSampler}} says when you can safely turn this off, what the fresh draws cost and the order your updates must come in. A fit that nothing changes between sweeps, such as one from \code{\link{bart}}, draws the same either way.
   }
}
\section{Engine limits}{
  Eight fixed values decide what the engine will represent and where it
  switches strategy. Each was measured on one machine (arm64 macOS, 10 cores);
  the five that a workload can profitably move are settings here, and the rest
  are limits of the representation or of a proposal family, with nothing found
  that moving would buy. A recommended range is given where a measurement
  supports one.

  \tabular{lllll}{
    \strong{Limit} \tab \strong{Where} \tab \strong{Default} \tab \strong{Recommended} \tab \strong{Settable} \cr
    Cuts per predictor \tab quantized predictor code \tab 65533 \tab up to the cap \tab no; \code{n.cuts} above it is refused \cr
    Categorical levels \tab quantized predictor code \tab 65535 \tab any real factor \tab no; a wider factor is refused by name \cr
    Ordered-factor levels \tab quantized predictor code \tab 65534 \tab any real factor \tab no; one code goes to the cut grid \cr
    Exact categorical enumeration \tab grow-from-root scan \tab 10 present levels \tab 8 to 14 \tab yes, \code{categoricalExhaustiveCap} \cr
    Perturb window \tab the perturb proposal \tab 1 grid position \tab 1 \tab yes, \code{n.perturb.cuts}, up to the cut cap or \code{Inf}; acceptance falls with width \cr
    Test-fit parallel cutoff \tab test-set fitting \tab 65536 rows \tab 8192 to 65536 \tab yes, \code{testFitParallelCutoff} \cr
    Predict parallel cutoff \tab \code{\link[=dbartsSampler-class]{predict}} \tab 50000 traversals \tab 3e4 to 1e5 \tab yes, \code{predictParallelCutoff} \cr
    Sparse density threshold \tab \code{dgCMatrix} storage \tab 0.2 \tab 0.05 to 0.5 \tab yes, \code{sparseDensityThreshold} \cr
  }

  Of the settings in this table, only the categorical enumeration cap changes
  what is sampled. The perturb window changes how a proposal moves, so it
  changes the draws, but not the posterior they target. The two parallel
  cutoffs buy time, and the density threshold buys memory; all three return
  bit-for-bit the same draws either side of themselves.
}
\value{
  An object of class \code{dbartsControl}. Besides the settings it was given, its \code{n.trees}, \code{useQuantiles} and \code{binary} slots read what the sampler that holds it runs, the model's count, the data's rule and whether the family is binary; they are copies the sampler writes, kept so that code that reads them goes on working, and the family alone decides \code{binary}. A control taken from a fit or a sampler carries all its run settings, and nothing else, into the next fit, through any function that takes a control. Where the call leaves out \code{verbose}, \code{keepFits}, \code{keepTrees}, \code{n.burn} or \code{n.threads}, the settings whose default in \code{\link{bart}} differs from the one here, the slot's value carries an attribute, \code{dbarts.unwritten}, so that \code{bart} keeps its own default for it; assigning the slot a value (\code{ctl@n.burn <- 200L}) removes the attribute, so the edit is used whatever its value, though a value copied from another such slot brings the attribute with it. Such a slot reads as its value in arithmetic and in \code{if}, but is not \code{identical} or \code{all.equal} to the bare value; a sampler's own control carries no such attribute. The slots \code{supplied} and \code{mirror} are for the package's own use and are not settings: the arguments the call named, and the values a sampler last wrote to its control.

  Printing one gives a short summary: the numbers most often set and any other setting that differs from its default. \code{str} shows every slot.
}
\seealso{
  \code{\link{dbarts}}
}
\examples{
## a small, single-chain, reproducible control for embedding a sampler in a
## larger Gibbs loop: one sample per run(), no burn-in, state cached on demand
control <- dbartsControl(n.chains = 1L, n.threads = 1L,
                         n.burn = 0L, n.samples = 1L, seed = 7L,
                         updateState = FALSE)
control

n <- 50L
x <- matrix(runif(n * 2L), n, 2L)
y <- x[, 1L] - x[, 2L] + rnorm(n, 0, 0.2)
sampler <- dbarts(y ~ x, control = control, n.trees = 25L)
samples <- sampler$run()
str(samples$train)
}
