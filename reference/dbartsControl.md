# Discrete Bayesian Additive Regression Trees Sampler Control

Convenience function to create a control object for use with a
[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) sampler.

Every integer-valued argument here (`n.samples`, `n.cuts`, `n.burn`,
`n.trees`, `n.chains`, `n.threads`, `n.thin`, `printEvery`,
`printCutoffs`, `categoricalExhaustiveCap`, `testFitParallelCutoff`,
`predictParallelCutoff`, `n.perturb.cuts`, `seed`) refuses a fractional
double, naming the argument, rather than silently truncating it - the
same whole-number rule every other count formal in the package follows,
since it too is coerced through this construction.

## Usage

``` r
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
    seed = NULL, updateState = TRUE, freshLatentsAfterChange = TRUE, ...)
```

## Arguments

- ...:

  Not used for new code: the channel that lets a retired argument
  spelling reach a message naming its successor, instead of R's own
  “unused argument” error. Any other name is refused. Removed in dbarts
  1.1-0.

- verbose:

  Logical controlling sampler output to console.

- keepTrainingFits:

  Logical controlling whether or not training fits are returned when the
  sampler runs, each forest's in a model of several forests included.
  These are always computed as part of the fitting procedure, so
  disabling will not substantially impact running time.

- keepFits:

  Logical controlling whether every per-observation channel - training
  fits, test fits, the heteroscedastic variance surface, and per-forest
  fits - is returned when the sampler runs; `keepTrainingFits` is the
  narrower, longstanding switch over the training channel alone,
  unaffected by this one. `FALSE` keeps none of them: a per-draw
  `callback` (see
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) and
  [`run`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md))
  gets the ones it names as each draw is produced, without the run ever
  materializing the full array, and test rows are not predicted unless
  the callback names `"test"`; variable counts and the scalar channels
  (`sigma`, `k`, ...) are kilobytes and are always kept, and `keepTrees`
  is the separate, unaffected recompute-from-saved-trees path. `FALSE`
  is the automatic default of
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) (not
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)) when
  `callback` is supplied and `keepFits` is not itself named. **Three
  warnings apply to `callback`**: a callback that crashes takes down the
  whole R session with no condition to catch; an interrupt cannot land
  while a call is running, so a callback that blocks hangs the session;
  and `keepFits = FALSE` means the sampler's `run()` returns those
  channels as `NULL` (present in the returned list, holding nothing)
  rather than omitting them -
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md)'s packaged
  fit instead OMITS them outright, and its
  `plot`/`extract`/`fitted`/`residuals`/`predict` name `keepFits` in the
  resulting error rather than failing on a bare `NULL`. On a
  `family = "hazard"`/`"hazard.probit"`/`"hazard.logistic"` fit, a
  per-draw `callback`'s draw struct counts person-period-EXPANDED rows,
  not subjects - the mapping back to (subject, period) is done in R and
  is not available to the callback.

- keepForestFits:

  Logical controlling whether a sampler of several forests returns each
  forest's own fits when it runs, `forestFits` at the training rows and
  `forestFits.test` at the test rows, beside their sum. Of these,
  `keepTrainingFits = FALSE` still drops the first and
  `keepFits = FALSE` both. It changes nothing on a sampler of one
  forest. ‘Memory’ in
  [`dbarts-package`](https://vdorie.github.io/dbarts/reference/dbarts-package.md)
  has a table of what each switch drops.

- useQuantiles:

  Deprecated: the rule belongs to the data, stated as `useQuantiles` on
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) and
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md).
  A value written here is read, after a warning once per session naming
  where to state it, and the argument is removed in dbarts 1.1-0. The
  slot is a copy: a sampler writes it with the rule its data object
  holds, so reading it gives the rule the sampler runs. A rule on a
  control taken from a fit is not the next fit's, and one that differs
  from what a call takes draws a warning on every call saying it is not
  used. Logical to determine if the empirical quantiles of the columns
  of predictors should be used to determine the tree decision rules. If
  `FALSE`, the rules are spaced uniformly throughout the range of
  covariate values, except that a numeric predictor with fewer distinct
  values than `n.cuts` gets one rule half-way between each pair of
  neighboring values, chosen in proportion to the gap's width. If
  `TRUE`, a numeric predictor's rules lie half-way between its sorted,
  distinct, finite values: at every such point when there are no more
  than `n.cuts` of them, and otherwise at `n.cuts` of them spread evenly
  over the whole column. See
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md)'s
  ‘Decision Rules’ details.

- treeShift:

  A string, one of `"auto"` (the default), `"always"` or `"never"`, for
  an extra Gibbs step per sampler iteration, taken before the trees are
  updated: a constant is added to every occupied leaf of each tree, with
  the constants summing to zero over the trees. The sum-of-trees
  function is therefore unchanged - the fits, the residual variance and
  any latent variables see exactly the state they would have - while the
  individual leaf values move, which can improve mixing where the
  ensemble's overall level is split among many trees. The shift is drawn
  from its exact conditional distribution, so the posterior being
  sampled is the same either way. Three values: `"always"` takes the
  step every iteration, `"never"` never takes it, and `"auto"` (the
  default) takes it for a forest exactly when that forest's tree
  structures are frozen - every structural element of `proposal.probs`
  zero - where the leaf values are the only thing left moving. The
  decision is made afresh each iteration, so a mixture frozen with
  `$setControl` part way through a run switches the step on from there.
  Where structure is being proposed the default takes no step and draws
  exactly the values it drew in previous versions. Applies to forests
  with the default constant leaves (including the monotone constraint
  and every binary, count, or survival family built on them); linear
  leaves and the heteroscedastic variance forest ignore it. It is the
  value of every forest that states none of its own
  ([`forest`](https://vdorie.github.io/dbarts/reference/forest.md)), and
  [`setControl`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  accepts a changed value between runs, installing it on those forests.

- rescaleTrees:

  Logical. A binary fit that draws `k` takes a step that multiplies
  every leaf of every tree by one factor and divides `k` by it: under
  the probit link every iteration, under the logistic link in about a
  quarter of them. This covers
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md),
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) and
  [`xbart`](https://vdorie.github.io/dbarts/reference/xbart.md) with
  `family = "probit"` or `"logistic"`, the probit and logistic hazards,
  binomial counts, a binary
  [`rbart_vi`](https://vdorie.github.io/dbarts/reference/rbart.md) fit,
  and the binary fits of bartCause. The factor is drawn from its exact
  conditional distribution, so the posterior being sampled is the same
  either way; the step changes how fast the chain gets there, because
  `k` and the leaf values are tied together and move slowly one at a
  time. `TRUE` (the default) takes the step. `FALSE` leaves it out: each
  iteration is a little faster (typically 0 to 11 percent in the cases
  measured) and the draws differ, but `k` mixes more slowly, so
  intervals from a run of the same length can be less accurate. In a
  model of several forests the step acts on all the forests with no
  `basis` that share `k` together, as one step; a forest with a `basis`
  and the variance forest never take it. The setting is the whole
  sampler's, so
  [`forest`](https://vdorie.github.io/dbarts/reference/forest.md) takes
  no such argument. A fit the step does not reach ignores this setting
  without a message, as `treeShift` does: gaussian and other responses,
  a held `k`, a fit with linear or monotone leaves, and a fit under the
  logistic link whose `k` prior has an infinite scale.
  [`setControl`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  accepts a changed value between runs, taking effect from the next
  iteration.

- keepTrees:

  A sampler saved to disk and reloaded needs its state stored first,
  with `storeState()`; `predict` on a sampler reloaded without it
  refuses, naming `storeState()` (see
  [`dbartsSampler-class`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)'s
  ‘Saving’ section). A logical that determines whether or not trees are
  cached as they are sampled. In all cases, the current state of the
  sampler is stored as a single set of `n.trees`. When `keepTrees` is
  `TRUE`, a set of `n.trees * n.samples` trees are set aside and
  populated as the sampler runs. If the sampler is stopped and
  restarted, samples proceed from the previously stored tree, looping
  over if necessary. The store costs about 24 bytes per node per tree
  per draw per chain - 23 MB per chain at 200 trees, 500 draws, and the
  eight nodes a tree averages at large \\n\\ - and does not grow with
  the number of observations.

- storage:

  The precision in which a fit keeps its running residual: `"double"`
  (the default) or `"single"`, which takes half the memory for the
  residual. Leaf draws and sums stay in double precision. Use `"double"`
  unless the data have about a million observations. There, with two or
  more chains running at the same time (see `n.threads`), `"single"` can
  make a fit about 1.3 times as fast; with one chain, up to about 1.15
  times. The gain depends on the machine: on Apple silicon it was about
  1.1 times with four chains and at most 3 percent with one or two. At
  100,000 observations or fewer expect no gain, and on some machines a
  fit is up to about 15 percent slower. `"single"` changes the sampled
  values slightly. It is supported only for continuous responses with
  the default constant leaves and no
  [`monotone`](https://vdorie.github.io/dbarts/reference/monotone.md)
  constraint; other models signal an error. Fixed when the sampler is
  created.

- n.samples:

  A non-negative integer giving the default number of samples to return
  each time the sampler is run; `NULL` (the default) means not set, and
  an explicit `NA` reads as `NULL` for one release, with a
  once-per-session warning. Generally specified by
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)
  instead, and can be overridden on a per-use basis whenever the sampler
  is
  [`run`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md).
  This is a per-`run()` RETURN count, unaffected by `n.thin` - unlike
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md)'s (and
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md)'s
  `ndpost`) same-named argument, which is a one-shot sweep budget
  divided by thinning; see `bart`'s `n.samples` item for the full
  boundary. A count a control given to `bart` states is kept draws,
  which `bart` does not divide by `n.thin`; one it leaves out takes
  `bart`'s default, divided by `n.thin`. `printEvery` counts kept draws
  too. `0` is accepted here (and by
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)) - a
  sampler meant to be driven by an outer sampler's own `run()` calls
  rather than this one's; `bart` and `xbart` both return posterior draws
  and refuse a thinned-to-zero budget instead.

- n.cuts:

  Deprecated: the cut count belongs to the data, stated as `n.cuts` on
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) and
  [`dbartsData`](https://vdorie.github.io/dbarts/reference/dbartsData.md).
  A value written here is read, after a warning once per session naming
  where to state it, and the argument is removed in dbarts 1.1-0. A
  control holds the count only until a fit takes it, and a sampler's
  control has none: `control@n.cuts` is `NULL` on a control no one wrote
  a count to. A positive integer or integer vector giving the number of
  decision rules to be used for each given predictor, read as
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md)'s `n.cuts`
  is: one number for every column, one per column, or by column or term
  name with `.default` for the rest, anything else being refused when
  the sampler is built. If for any predictor more values are specified
  than are coherent, fewer are used: a cut point is held once, so a
  predictor whose range is too narrow to hold that many distinct equally
  spaced points gets fewer, and a constant predictor gets one. It does
  not reach a factor predictor of either kind: an unordered factor
  splits on level subsets and an ordered one at its declared level
  midpoints, a factor's grid following its level table rather than a
  count. See the ‘Decision Rules’ section of
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md) for
  how the rules themselves are placed.

- n.burn:

  A non-negative integer determining how many samples, if any, are
  thrown away at the beginning of a run of the sampler.

- n.trees:

  Deprecated: the number of trees belongs to the model, stated as
  `n.trees` on
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md),
  [`dbartsSpec`](https://vdorie.github.io/dbarts/reference/dbartsSpec.md)
  and [`bart`](https://vdorie.github.io/dbarts/reference/bart.md), or on
  a [`forest`](https://vdorie.github.io/dbarts/reference/forest.md). A
  count written here is read, after a warning once per session naming
  where to state it, and the argument is removed in dbarts 1.1-0; beside
  a forest that states its own count it is refused, and where every
  forest has a `basis` it has no forest to belong to and is refused. The
  slot is a copy: a sampler writes it with the count at the fitting
  function's level, the `n.trees` the call gave, which the forests with
  no `basis` that state no count split (a forest that states its own
  count sits outside it), so a model of `n.trees = 75` beside
  `forest(x1, n.trees = 10)` and two forests that state none reads 75
  and runs 10, 38 and 37 trees. It is `NA` wherever the call's count
  reaches no forest, every forest with no `basis` stating its own or
  every forest having a `basis`; a model of one forest reads that
  forest's count. A carried `NA` is no count and draws no not-used
  warning. A control taken from a fit sets no count for the next one,
  and a count it carries that differs from what the call takes draws a
  warning on every call saying it is not used. A written `NULL` is the
  argument left out, and a fresh control states none.

- n.chains:

  A positive integer detailing the number of independent chains for the
  sampler to use.

- n.threads:

  A positive integer giving a total thread budget, distinct from
  `n.chains`: chains run in parallel across it, but tree sampling itself
  uses at most one thread per chain, so within-chain parallelism is not
  shipped and a budget above `n.chains` buys the sampler's own sweep
  nothing - it was built and measured (best case about 3 percent faster
  at four threads on one chain, and slower than serial at two and at
  eight) and closed rather than shipped. The surplus is not wasted
  outright: it still feeds the test-fit pool, used at or above
  `testFitParallelCutoff` test rows, and
  [`predict`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)'s
  own fan-out. Defaults to the number of cores that
  [`guessNumCores`](https://vdorie.github.io/dbarts/reference/guessNumCores.md)
  finds, or to `n.chains` if that is smaller, and to one where the cores
  cannot be counted. It is no more than two under `R CMD check`, which
  sets the environment variable `_R_CHECK_LIMIT_CORES_`. A stated `NA`
  is refused; a larger, explicit budget is accepted, and
  [`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md) and
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md) warn once
  per fit, naming both counts, that the excess goes unused for sampling.

- n.thin:

  A positive integer determining how many iterations the MCMC chain
  should jump on the decision trees alone before recording a sample.
  Serves to “thin” the samples against serial correlation. `n.samples`
  are returned regardless of the value of `n.thin`.

- printEvery:

  If `verbose` is `TRUE`, every `printEvery` potential samples (after
  thinning) will issue a verbal statement. Must be a positive integer.

- printCutoffs:

  A non-negative integer specifying how many of the decision rules for a
  variable are printed in verbose mode.

- categoricalExhaustiveCap:

  A positive integer of at least 2 and at most 30 giving the number of
  categories PRESENT at a node up to which the grow-from-root scan
  ([`growFromRoot`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md),
  and [`bart`](https://vdorie.github.io/dbarts/reference/bart.md)'s
  `n.grow.sweeps`) scores every balanced partition of them, \\2^{P-1} -
  1\\ candidates. Above it the scan scores the \\P - 1\\ sorted prefixes
  instead. This is the one setting here that changes the draws: the
  proposal family above the cap is a different one. Raising it is
  affordable in a narrow band and never beyond - the candidate set
  doubles per level - and cost is not what it protects at its default,
  where enumerating 511 candidates measures the same as emitting 11
  prefixes, the per-proposal cost being the histogram over node members
  that precedes the enumeration. The Metropolis-Hastings birth move
  draws its categorical rules from the prior and never enumerates, so
  this reaches only the grow-from-root path. Fixed when the sampler is
  created.

- testFitParallelCutoff:

  A positive integer giving the number of test rows at or above which a
  chain fits its test matrix across its share of the thread budget
  instead of on its own thread. Time only: the two paths compute in the
  same order and return bit-for-bit the same fits. The default sits past
  the measured crossover on the machine it was measured on - four
  threads win 1.54 times at 65536 rows and 2.97 times at 262144, while
  the serial path already costs 16.5 msec per iteration at 32768 - so a
  caller with large test sets and threads to spare may lower it.
  Requires `n.threads` above `n.chains`; with no surplus budget no chain
  has a pool to route into. Fixed when the sampler is created.

- predictParallelCutoff:

  A positive integer giving the number of tree traversals (rows times
  trees times draws) at or above which
  [`predict`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  spreads a replay over `n.threads` workers instead of running it
  inline. Time only: each worker owns its own output range and nothing
  is summed across workers, so a replay is identical however it is dealt
  out. The default is calibrated - the crossover measures between 3e4
  and 1e5 traversals, the fan-out reaching 1.5 times at 1e5 and
  saturating near 3.5 times on four threads. Fixed when the sampler is
  created.

- sparseDensityThreshold:

  A number in \\\[0, 1\]\\ giving the nonzero fraction at or below which
  a column of a sparse (`dgCMatrix`) design is stored as a rank bitmap
  rather than as one code per row. Memory against time: at the default a
  rank-stored column costs about 38 percent of a sweep in decode and
  holds about 3.5 times less than the dense layout. The layout changes
  no draw: a fit is the same to the last bit either way. Which side of
  that trade is worth taking depends on the design and the machine,
  which is why it is a setting. Read once, when the sampler's data are
  built, and fixed thereafter: a change through `setControl` is refused
  by name rather than silently relayouting nothing.

- proposal.probs:

  Named numeric vector, optionally specifying the proposal rules and
  their probabilities. Elements should be `"birth_death"`, `"swap"`,
  `"change"`, `"perturb"` and `"rule_gibbs"` to control tree structure
  proposals, and `"birth"` to give the relative frequency of birth/death
  in the `"birth_death"` step; every element must carry one of these
  names, and an unnamed vector or an unknown name is an error listing
  them. The five structural probabilities must sum to one. All five
  structural probabilities zero is the frozen mixture: no structural
  proposal is made, the tree structures stand where they are, and only
  the leaf values, `sigma` and the family's latents keep being drawn,
  which is how a fitted forest is re-sampled as a fixed basis. Under
  `dbartsControl`'s default `treeShift = "auto"` a frozen forest
  additionally takes the level-shifting Gibbs step each iteration, the
  leaf values then being the only thing left to move. An unnamed
  `"perturb"` or `"rule_gibbs"` is taken as zero and resolved before the
  rest; an unnamed `"swap"` is taken as zero, and a single remaining
  unnamed element takes the residual, so `c(birth_death = 0.7)` is
  birth/death 0.7, swap 0, change 0.3, perturb 0, rule_gibbs 0 and
  `c(birth_death = 0.5, change = 0.4)` is swap 0.1; naming only the
  zero-default moves `"swap"`, `"perturb"` and `"rule_gibbs"` leaves the
  birth/death-versus-change split undetermined and is an error. The
  default is
  `c(birth_death = 0.6, swap = 0, change = 0.4, perturb = 0, rule_gibbs = 0, birth = 0.5)`.
  A `"swap"` element exchanges a parent's split rule with a child's; it
  defaults to zero because at forests of 75 trees and more dropping it
  changed accuracy, coverage and mixing little in simulation (see NEWS),
  but with `n.trees = 1` it is the only move that rotates a rule up the
  tree, so single-tree fits should set it positive (0.1 was the
  historical default, and is
  [`bartBT`](https://vdorie.github.io/dbarts/reference/bartBT.md)'s). A
  `"perturb"` element displaces one node's split point by at most
  `n.perturb.cuts` cut positions, one by default, while keeping its
  variable and the tree's shape; it defaults to zero, and only ordinal
  (numeric) columns can be perturbed. A `"rule_gibbs"` element replaces
  one nog node's rule - a node whose two children are both leaves - with
  a draw from that rule's own full conditional over the available
  ordinal variables and their admissible cuts, so its acceptance is one;
  it defaults to zero, it acts only where the node's own rule is
  ordinal, and it is inert on an all-categorical design. A positive
  share that no forest taking it can use is refused: with `linear()`
  leaves, and where only a variance forest would take it. Unlike the
  four engine settings above, this one is not fixed at creation:
  [`setControl`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  accepts a changed mixture between runs, installing it on every forest
  that states none of its own, on every sampler, DART fits, models of
  several forests and multinomial ones included - with the priors, as at
  creation, on a sampler whose `$setModel` takes a model - and a refused
  install rolls the stored control back. It is the mixture of every
  forest that states none of its own
  ([`forest`](https://vdorie.github.io/dbarts/reference/forest.md),
  [`varianceForest`](https://vdorie.github.io/dbarts/reference/varianceForest.md)).

- n.perturb.cuts:

  The most cut positions a perturb proposal moves a split either way: a
  displacement is drawn uniformly from the cuts within that many
  positions of the current one, clipped to those the node's ancestors
  and descendants allow. A whole number from 1 to the cut cap of 65533,
  or `Inf`, the explicit window over the node's whole range; a finite
  value above the cap is refused, the message naming 65533 and `Inf` as
  the ways to ask for it. The setting is a maximum, and the window stops
  at the node's range, so a value under the cap that exceeds a
  predictor's own number of cuts is taken and means that whole range.
  The default, 1, is the window the perturb move has always used. It
  changes how the proposal moves, not the posterior it targets;
  acceptance falls as the window widens. Like `proposal.probs`,
  [`setControl`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  accepts a changed value between runs, installing it with the mixture.
  It is the window of every forest that states none of its own
  ([`forest`](https://vdorie.github.io/dbarts/reference/forest.md),
  [`varianceForest`](https://vdorie.github.io/dbarts/reference/varianceForest.md)).

- seed:

  Random number generator seed. `NULL` (the default) means not given
  here and resolves to the slot's unseeded value, which leaves the
  object unseeded. An explicit `NA` is a missing value and is refused.
  Every chain then runs its own generator; a seed given instead drives a
  dedicated generator that in turn hands each chain its own seed,
  leaving R's stream untouched. Seeded results do not depend on the
  thread count, and a single-chain run with a given seed reproduces the
  first chain of a multi-chain run with the same seed. Unseeded, chain
  generators are seeded from R's stream at creation, so
  [`set.seed`](https://rdrr.io/r/base/Random.html) beforehand suffices
  for reproducibility; sampling itself never advances R's stream, though
  `copy()` of an unseeded sampler, and the first use of an unseeded
  sampler reloaded from a saved state, each draw fresh chain seeds from
  R's stream again. See the Reproducibility section of
  [bart](https://vdorie.github.io/dbarts/reference/bart.md) for the full
  picture.

- updateState:

  Logical setting the default behavior for many
  [sampler](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  methods with regards to the immediate updating of the cached state of
  the object. A current, cached state is what
  [saving](https://rdrr.io/r/base/save.html)/[loading](https://rdrr.io/r/base/load.html)
  the sampler needs, and it is also the state a `setState` restores to
  undo a `setWeights` or other mutation (see
  [dbarts-embedding](https://vdorie.github.io/dbarts/reference/dbarts-embedding.md)).

- freshLatentsAfterChange:

  Logical, for a `logistic`, `binomial` or `nbinom`
  [sampler](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  that your own code changes between sweeps. With `TRUE`, once such a
  change reaches any row, every later sweep draws all the latents fresh.
  With `FALSE`, only the rows a change reached are drawn fresh. The
  other rows are drawn by a step from their last latents, which is
  faster at large shapes. ‘Changing data between sweeps’ in
  [`dbartsSampler`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md)
  says when you can safely turn this off, what the fresh draws cost and
  the order your updates must come in. A fit that nothing changes
  between sweeps, such as one from
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md), draws the
  same either way.

## Engine limits

Eight fixed values decide what the engine will represent and where it
switches strategy. Each was measured on one machine (arm64 macOS, 10
cores); the five that a workload can profitably move are settings here,
and the rest are limits of the representation or of a proposal family,
with nothing found that moving would buy. A recommended range is given
where a measurement supports one.

|  |  |  |  |  |
|----|----|----|----|----|
| **Limit** | **Where** | **Default** | **Recommended** | **Settable** |
| Cuts per predictor | quantized predictor code | 65533 | up to the cap | no; `n.cuts` above it is refused |
| Categorical levels | quantized predictor code | 65535 | any real factor | no; a wider factor is refused by name |
| Ordered-factor levels | quantized predictor code | 65534 | any real factor | no; one code goes to the cut grid |
| Exact categorical enumeration | grow-from-root scan | 10 present levels | 8 to 14 | yes, `categoricalExhaustiveCap` |
| Perturb window | the perturb proposal | 1 grid position | 1 | yes, `n.perturb.cuts`, up to the cut cap or `Inf`; acceptance falls with width |
| Test-fit parallel cutoff | test-set fitting | 65536 rows | 8192 to 65536 | yes, `testFitParallelCutoff` |
| Predict parallel cutoff | [`predict`](https://vdorie.github.io/dbarts/reference/dbartsSampler-class.md) | 50000 traversals | 3e4 to 1e5 | yes, `predictParallelCutoff` |
| Sparse density threshold | `dgCMatrix` storage | 0.2 | 0.05 to 0.5 | yes, `sparseDensityThreshold` |

Of the settings in this table, only the categorical enumeration cap
changes what is sampled. The perturb window changes how a proposal
moves, so it changes the draws, but not the posterior they target. The
two parallel cutoffs buy time, and the density threshold buys memory;
all three return bit-for-bit the same draws either side of themselves.

## Value

An object of class `dbartsControl`. Besides the settings it was given,
its `n.trees`, `useQuantiles` and `binary` slots read what the sampler
that holds it runs, the model's count, the data's rule and whether the
family is binary; they are copies the sampler writes, kept so that code
that reads them goes on working, and the family alone decides `binary`.
A control taken from a fit or a sampler carries all its run settings,
and nothing else, into the next fit, through any function that takes a
control. Where the call leaves out `verbose`, `keepFits`, `keepTrees`,
`n.burn` or `n.threads`, the settings whose default in
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md) differs from
the one here, the slot's value carries an attribute, `dbarts.unwritten`,
so that `bart` keeps its own default for it; assigning the slot a value
(`ctl@n.burn <- 200L`) removes the attribute, so the edit is used
whatever its value, though a value copied from another such slot brings
the attribute with it. Such a slot reads as its value in arithmetic and
in `if`, but is not `identical` or `all.equal` to the bare value; a
sampler's own control carries no such attribute. The slots `supplied`
and `mirror` are for the package's own use and are not settings: the
arguments the call named, and the values a sampler last wrote to its
control.

## See also

[`dbarts`](https://vdorie.github.io/dbarts/reference/dbarts.md)

## Examples

``` r
## a small, single-chain, reproducible control for embedding a sampler in a
## larger Gibbs loop: one sample per run(), no burn-in, state cached on demand
control <- dbartsControl(n.chains = 1L, n.threads = 1L,
                         n.burn = 0L, n.samples = 1L, seed = 7L,
                         updateState = FALSE)
control
#> An object of class "dbartsControl"
#> Slot "binary":
#> [1] FALSE
#> 
#> Slot "verbose":
#> [1] FALSE
#> attr(,"dbarts.unwritten")
#> [1] FALSE
#> 
#> Slot "keepTrainingFits":
#> [1] TRUE
#> 
#> Slot "keepFits":
#> [1] TRUE
#> attr(,"dbarts.unwritten")
#> [1] TRUE
#> 
#> Slot "keepForestFits":
#> [1] TRUE
#> 
#> Slot "useQuantiles":
#> [1] FALSE
#> 
#> Slot "levelGibbs":
#> [1] NA
#> 
#> Slot "rescaleTrees":
#> [1] TRUE
#> 
#> Slot "keepTrees":
#> [1] FALSE
#> attr(,"dbarts.unwritten")
#> [1] FALSE
#> 
#> Slot "storage":
#> [1] "double"
#> 
#> Slot "n.samples":
#> [1] 1
#> 
#> Slot "n.burn":
#> [1] 0
#> 
#> Slot "n.trees":
#> [1] 75
#> 
#> Slot "n.chains":
#> [1] 1
#> 
#> Slot "n.threads":
#> [1] 1
#> 
#> Slot "n.thin":
#> [1] 1
#> 
#> Slot "printEvery":
#> [1] 100
#> 
#> Slot "printCutoffs":
#> [1] 0
#> 
#> Slot "categoricalExhaustiveCap":
#> [1] 10
#> 
#> Slot "testFitParallelCutoff":
#> [1] 65536
#> 
#> Slot "predictParallelCutoff":
#> [1] 50000
#> 
#> Slot "sparseDensityThreshold":
#> [1] 0.2
#> 
#> Slot "proposal.probs":
#> birth_death        swap      change     perturb  rule_gibbs       birth 
#>         0.6         0.0         0.4         0.0         0.0         0.5 
#> 
#> Slot "n.perturb.cuts":
#> [1] 1
#> 
#> Slot "seed":
#> [1] 7
#> 
#> Slot "updateState":
#> [1] FALSE
#> 
#> Slot "freshLatentsAfterChange":
#> [1] TRUE
#> 
#> Slot "call":
#> `NA`()
#> 
#> Slot "supplied":
#> [1] "n.samples"   "n.burn"      "n.chains"    "n.threads"   "seed"       
#> [6] "updateState"
#> 
#> Slot "n.cuts":
#> NULL
#> 
#> Slot "mirror":
#> NULL
#> 

n <- 50L
x <- matrix(runif(n * 2L), n, 2L)
y <- x[, 1L] - x[, 2L] + rnorm(n, 0, 0.2)
sampler <- dbarts(y ~ x, control = control, n.trees = 25L)
samples <- sampler$run()
str(samples$train)
#>  num [1:50, 1] -0.159 -0.339 0.88 -0.315 0.359 ...
```
