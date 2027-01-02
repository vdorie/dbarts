# dbarts architecture

A contributor orientation to the engine as it exists today: what runs where,
and which layer owns which decision. The proposals and landing records behind
it are in docs/design/, anchored by core-generalization.md.

## Layering

    R/                        bart (the front door; bart2 is its one-release
                               alias), bartBT (0.9-x's BayesTree-style door),
                               dbarts, xbart; the dbartsSampler reference
                               class (R/dbarts.R)
                               |
                               v  method calls
    R/bartcore.R               engine-specific method bodies the reference
                               class delegates to
                               |
                               v  .Call, C_-prefixed entry points
    src/R_interface_bartcore.cpp   the bridge: SEXP <-> engine types,
    src/R_interface_bartcore_common.hpp   PROTECT bookkeeping, error
                               conversion
    src/bridge_core.{hpp,cpp}  its half with no R in it, shared with the flat
    src/refusal.{hpp,cpp}      C API (src/C_interface.cpp): the sampler's
                               holder, the refusals
                               |
                               v  dbarts_sampler_spec + SpecExtension
    src/sampler_build.{hpp,cpp}    checks a description and makes the sampler
                               |
                               v  bartcore::createSampler(...) [one call, at creation]
    src/bartcore/facade.hpp    SamplerBase, the type-erased boundary, and
    src/bartcore/capabilities.hpp  what only some samplers offer
    src/bartcore/factory.hpp   the factories, which choose Sampler<L>
                               |
                               v  one vtable hop per call thereafter
    src/bartcore/{sampler,chain,combiner,model,moves,grow,scan,tree,
                  tree_rows,leaf_map,leaf_cache,linear_sums,data,sweep_check}.hpp
                               the header-only C++20 engine (bartcore.hpp
                               is the umbrella include)
                               |
                               v  calls into
    src/misc/*, src/external/*, src/rc/*
                               compiled support libraries: vector kernels,
                               some chosen by processor at load, and threads
                               (misc.a); RNG and IO (external.a);
                               bounds-checked SEXP extraction (rc.a)

A second path down from compiled code: `inst/include/dbarts/dbarts.h` is the
only shipped header, a flat C API (`dbarts_sampler_*` entry points reached
through `R_GetCCallable`) that `LinkingTo: dbarts` consumers such as
stan4bart build against without seeing any C++ types. A consumer creates the
sampler in R and hands the C API the handle from its external pointer. The
implementation (`src/C_interface.cpp`) shares the bridge core with the
R-facing `.Call` entry points.

Above the reference class, sampler creation has one resolution step.
`bart` and `bartBT` build their samplers by calling `dbarts()`, and
[`resolveSamplerSpec`](../R/spec.R) turns `dbarts()`'s arguments - the
family object, which carries the residual prior
(`gaussian(sigma = chisq(3, 0.9))`), the tree and leaf prior objects, and the
control - into the `(control, model, data)` triple plus the resolved response
family that construction consumes. It is exported as `dbartsSpec()`
(docs/design/consumer-spec-surface.md). `xbart` builds its per-fold samplers
itself.

A model of several forests is written as `forest()` terms of the formula or
as a `forests` list, and the two are one declaration by the time they reach
that step. [`ingestFormulaTerms`](../R/formulaTerms.R) reads a formula's
terms into the same `forest()` specifications a list holds, and a forest's
basis, written as the right-hand side of a model formula, is read by
[`readForestBasis`](../R/forestBasis.R) and built by
[`buildCodeBasis`](../R/forestBasis.R) whichever way it was written, on the
rows the data object keeps. The class of a basis decides what its forest
multiplies, levels or numbers, at every door and for the life of the sampler,
and a factor's levels ride the data object beside its block of indicator
columns, in `data@basis.levels` (docs/design/forest-kind-by-class.md), and a
numeric column's scale, which the engine takes at a first creation for a
forest that states no sd, rides it in `data@basis.scale` and is handed to every
later creation (docs/design/forest-multiplier.md); a fit's
`bases` holds the factor for a forest of levels. Each forest's record rides the model, in `model@forests` (one
`dbartsForestRecord` a forest), and the bridge reads every forest's settings
from it: the tree count and what the caller stated of it, base and power, the
hold, the stated `sd` (NA where none is stated), a drawn coefficient's
prior (a student() df, or Inf for normal() on a forest with no basis), the predictors, interactions, blocks, label and move
settings, and the record that rebuilds a basis at new rows, R's own `terms`
(docs/design/written-surface.md). The variance forest's record rides
`model@variance`, and the category count, the shape setting and the hazard
periods ride their own model slots; the censoring status and the quantile rule
ride the data object, in `data@status` and `data@useQuantiles`. A control holds
run settings: its `n.trees`, `useQuantiles` and `binary` are copies the sampler
writes from the model and data ([`mirrorControl`](../R/records.R)), and the bridge
reads none of them; a control taken from a fit states none of them to the next
fit or sampler ([`controlValueKind`](../R/records.R)). A forest's default tree count and tree prior go by whether
it has a basis, and the model's tree prior holds the first forest's
(docs/design/forest-defaults-by-kind.md). The anchor and the unit the engine
derived at the first creation ride the data object: the engine divides a stated
`sd`, which is in the response's units, by the unit, and holds the calibration
map and every default, so R derives none of it
(docs/design/forest-sd-unit.md).

The sampler lives in C++ and the R object holds an external pointer to it, a
`bartcore::SamplerBase`. What the engine derived from the data and holds -
the cut grids, the response range, a calibration map's anchor - is recorded
on the R object's data object, which a copy or a reload re-creates the engine
from (docs/design/state-frame-prior.md). `src/bartcore/` is header-only: it compiles into
whichever translation unit includes it - the R bridge, the C API, `tests/cpp`
- and is not itself a library. `misc.a` is a library because its SIMD kernels
are compiled once per instruction set in separate translation units that
cannot move into a consumer's.

Below the bridge, the math and the printing are chosen when the code is
compiled. The engine and the support library call six math names ([`ext_pnorm`, `ext_qnorm`, `ext_dnorm`, `ext_qt`, `ext_qchisq`, `ext_lchoose`](../src/include/external/nmath.h)),
which, pnorm aside, are R's own routines in the R package, so every draw is
what R computes, and print through [`ext_printf`](../src/include/external/io.h),
R's console there. A build that defines `DBARTS_HOST_STANDALONE` gets a copy
of R's routines (standalone/nmath, outside the package tarball, renamed so it
never clashes with R's) and standard output instead. What the bridge's shared
half asks of the program around it - catch a jump out of a callback, poll for
an interrupt, print a warning - is declared in src/host.hpp and answered by
src/host_r.cpp in the package and standalone/host_standalone.cpp in such a
build. tests/cpp's standalone-math and standalone-consumer targets are that
build's recipe, the second a C program that makes and runs samplers through
dbarts.h alone; standalone-draws holds what it draws to the package's, and the
nmath suite holds the copy to R's values. pnorm is the package's own in either
build ([`dbarts_pnorm5`](../src/external/pnorm.c)): R's, with its scalings by
powers of two written as products, which gives R's values, compiled as R is, in
less time. The log-gamma is the C library's in either build, taken
through [`misc_logGamma`](../src/misc/logGamma.c), its reentrant form, since
`lgamma` itself writes a process-wide global that chains on worker threads
would race on, and the Student-t log-likelihood is the engine's own density
(`misc::StudentTLogDensity`, misc/studentT.hpp) for the same reason: R's `dt`
reaches that `lgamma` at a non-integer df.

## Dispatch tiers

Four tiers, chosen by how much work each dispatch decision amortizes over:

| Granularity   | Mechanism                              | Example                              |
|---------------|-----------------------------------------|--------------------------------------|
| Per R call    | one virtual call through `SamplerBase`  | run, setPredictor, setOffset         |
| Per iteration | virtual calls on the response family and the forest combiner; plain struct calls on the tree and DART priors | latent refresh, sigma/k/DART draws, glue draws |
| Per node op   | template instantiation selected at compile time; switch over a closed set | move type (moves.hpp), kernel table lookup |
| Per observation | monomorphic loops and kernel calls, no dispatch | partition compare, suffstat accumulation |

The leaf model (`ConstantGaussianLeaf` and its constrained variant
`MonotoneConstantGaussianLeaf`, `LinearGaussianLeaf`, `GPGaussianLeaf`, and
the variance forest's `ConstantVarianceLeaf`, all in
`src/bartcore/model.hpp`) is a compile-time template parameter `L`, threaded
through `Sampler<L>` -> `Chain<L>` -> `Forest<L>` and the free functions in
`src/bartcore/moves.hpp` because it sits inside the per-observation and
per-node-op tiers: `logIntegratedLikelihoodForNode` must inline. The response
family is chosen once per chain and called through a handful of per-iteration
virtual hops, so runtime polymorphism costs it nothing.

## The facade

`src/bartcore/facade.hpp` defines `SamplerBase`, an abstract class exposing
every operation a host needs (run, the setters, tree and state serialization,
prediction, queries). `Sampler<L, ResidT = double>` (sampler.hpp) is its one
implementation, a `final` class template. The base exists because the leaf
model is a compile-time parameter, which forces type erasure: it is the one
type the rest of the package holds a pointer to, so no caller of the engine
has to be templated on `L` itself. No virtual has a default argument, since a
default binds from the static type of the object; the shorter spellings are
non-virtual overloads on the base, which `Sampler` re-exposes.

`SamplerBase` holds what every sampler answers. What only some samplers can do
is on ten small interfaces, facets, in
[`SamplerCapabilities`](../src/bartcore/capabilities.hpp): one for a free
residual scale (`setSigma`), one for a variance forest's reads, one for the
amplitude coupling's bases and weights, and so on, each present by a fact fixed
at creation. A caller asks `capabilities()` and gets a pointer to each facet
the sampler has and null for the rest, so the test for a function and the
function are one thing. A count or a setting comes from `shape()`, a fixed fact
of the kind of response from its row (`responseFacts`, model.hpp). `Sampler`
inherits the facets privately, so `capabilities()` is the one way to them from
outside, and a const sampler hands out the reads alone.

`ResidT` is a second compile-time parameter, carrying the opt-in fp32
residual storage (`storage = "single"`;
docs/design/reduced-precision-storage.md). It mints two extra
instantiations, the constant leaf and the monotone one with `ResidT = float`,
for every family but multinomial and for several forests. Linear leaves,
a multinomial response and the variance forest are in `double` always.

Selection of `ResidT` happens in
[`withStoredType`](../src/bartcore/factory.hpp) alone, and of `L` in
[`withLeaf`](../src/bartcore/factory.hpp), which calls it and which the two
factories for one forest call (`createSampler`, and `createSamplerOverStore` for
a store built beforehand); those for several forests and for a multinomial
response build constant leaves only. All four, called from the bridge at
sampler creation, first ask one shared predicate,
[`compositionIsRefused`](../src/bartcore/factory.hpp), so they cannot drift
apart: a variance forest, say, is refused for any family other than gaussian
and aft, with designated leaf covariates, with Student-t residuals, with an
active monotone constraint or beside several forests. Nothing re-dispatches
on `L` thereafter.

## Model concepts and their shipped implementations

`src/bartcore/model.hpp` defines two independent extension points, dispatched
by two different mechanisms.

**Leaf model** - compile-time, via C++20 concepts, each a named set of
requirements a type must satisfy to instantiate a template.
`LeafModelCore` is the base requirement, a closed-form
`logIntegratedLikelihoodForNode`. It refines into `ScalarLeafModel` (one
parameter per leaf, scored and drawn from two sums its node holds:
`ConstantGaussianLeaf` and the variance forest's `ConstantVarianceLeaf`) and
`VectorLeafModel` (`numParams()` doubles per leaf, fits evaluated per
observation: `LinearGaussianLeaf`).
`IntegrableLeafModel` is the union of the two, and it is what the
templates in `chain.hpp`, `sampler.hpp` and `moves.hpp` are constrained on.

Every shipped leaf model requires a closed-form marginal likelihood, and one
kernel samples the tree structure: the conjugate Metropolis-Hastings moves in
`moves.hpp` (see "Tree moves"). `src/bartcore/grow.hpp` is a second tree
builder, XBART-style root-down construction, but it initializes a forest
rather than sampling from its posterior: stationarity belongs to the exact
moves that follow, so a grown forest need only be a legal chain state. It is
reached as `dbartsSampler$growFromRoot` (docs/design/grow-from-root.md).

**Response family** - runtime, via a virtual base class. `ResponseModel`
(model.hpp) owns the working response and weights the sweep reads, latent
refresh, sigma draws, and the response-side mutation entry points. The
concrete class is chosen with a `switch` on `ResponseKind`, one value per
class, inside `Chain`'s constructor (`src/bartcore/chain.hpp`). A factory is
asked for a `ResponseFamily`, and `responseKindFor` gives the kind: the same
name, or Student-t for gaussian with a finite residual df. The multinomial
model names its kind in its own construction path. Every chain in a sampler
shares the same kind.

What is fixed about a kind - whether it has a residual scale, takes trials,
leaves the weight channel free, and the rest - is one constant row,
`ResponseFacts`, stated in its class. `responseFacts` reads it by kind, and the
chain, the sampler and the factories ask the row, never the family's name.

**Split-variable selection**: `CGMTreePrior` (model.hpp) owns the
depth-decaying growth probability and the split-variable log-probability -
uniform over available variables by default, or weighted by
`splitProbabilities` when DART is active, in which case `DartPrior`
Gibbs-updates those weights from each iteration's per-variable split counts.
Both are plain, non-virtual structs held by value inside `Forest<L>`: one
instance per forest, no dispatch, since a chain's split-selection policy
never changes after construction.

## Forests and combiners

A `Forest` (`src/bartcore/combiner.hpp`) is one ensemble of the backfitting
sampler: its trees, their fits, its running residual, its leaf model
instance, its split selector, and its own tree count, move probabilities and
`k` hyperprior. A chain holds a vector of forests - one for most models, two
for BCF, one per category for multinomial.

When a chain holds more than one forest it delegates their coupling to a
`ForestCombiner<L, ResidT>` (combiner.hpp), which answers two questions per
sweep: `formForestResponse` gives forest f the response and precisions its
own leaf draws see, the residual net of every other forest's scaled
contribution; and `combinedFits` returns the per-observation
location all the forests together imply, which the response family's latent
and sigma draws consume. Which rows a leaf of forest f may hold is not a
question for the coupling: a row a forest's precisions zero is still a member
there. A single-forest chain carries no combiner.

`AmplitudeForestCombiner` is the multiplier family. Each forest carries a
`ForestBasis` - an n x q row-major matrix - and an amplitude block of q
coefficients; the forest's multiplier for observation i is the dot product of
the two, and the combined location is the sum over forests of multiplier
times forest fit. A forest whose multiplier is a plain scalar carries a dense
all-ones column, so there is exactly one multiplier path. Amplitudes are
drawn jointly per forest from a Gaussian full conditional (`drawGlue`),
optionally under a half-Cauchy scale mixture, and `setForestBasis` is the
only route that replaces a basis on a live sampler. BCF is the two-forest
instance: the prognostic forest takes a one-column basis and a single
amplitude, the treatment forest the (1 - z, z) indicator pair and the two
treatment scales. `MultinomialForestCombiner` instead couples K symmetric
category forests through a softmax likelihood, with a one-vs-rest
Polya-Gamma augmentation drawn against the current margins immediately
before each category's own forest updates (`drawForestGlue`).

A forest's cached fits (`totalFits`) are kept by difference updates, so they
may differ from the forest's leaves gathered in tree order by rounding only.
A transform that writes leaf values in bulk makes the same change to the
cache in place: the multinomial level shift in `afterCombine` and the
level-fiber shift add to it, and the rescaling steps multiply it, with the
rounding it carries. `Chain::run` checks the rule in debug builds.

Difference updates never give rounding back: a sweep at an offset of 1e16
would leave errors near 1 in the cache of a fit near 1, single storage
drifts a little at any size (a row whose residual is far has its trees summed
every sweep, [`sumFarRows`](../src/bartcore/chain.hpp)), and the factors of
successive rescaling steps compound. So every 100th sweep of a chain
(`totalFitsSumInterval`) ends each forest by summing its trees in place of the
last difference update. The chain counts its own sweeps, over any number of
runs, and nothing it holds decides when, so neither the cutting of a run, the
threads, nor a value at a row out of the likelihood moves a draw. One family
adds sums of its own: at a negative binomial shape r under 1e-6 the working
response is near 1/r, and such a sweep ends in a sum
(`ResponseModel::workingResponseIsFar`). A state carries neither the count nor
the cache: an install sums the trees and starts the count again. Up to 99
sweeps after a visit to a far larger scale therefore still run on totals that
are off by its rounding. A growing sweep, whose scan costs many times a sum,
sums its trees each time.

Two per-observation channels ride alongside, only one of them per-forest.
`Chain::setForestWeights` installs a precision factor composed into forest f's
leaf conditionals alone (`composeForestWeights`), admitted only by a combiner
whose `supportsForestWeights` is true. `Chain::setActiveRows` is global: a 0/1
mask saying which rows are in the data set this sweep, which every response
takes. An all-ones mask installs nothing and any element other than 0 or 1 is refused.
The mask is also where probit and ordinal fits put 0/1 case weights, since
neither family has a weight channel (`enforceWeightPolicy`,
docs/design/active-rows-mask.md).

Split availability is restricted per forest, not per chain: a forest may
carry a column mask (BCF moderators, a column-restricted variance forest) and
an `InteractionConstraint` (`src/bartcore/tree.hpp`), a maximum interaction
order plus a forbidden co-occurrence adjacency that every tree of that forest
borrows. A donor grown under a different restriction may hold a tree the
destination forbids: a warm start declines it before touching live state
and, forced, cuts the tree back at the split, as a state install does
(`Chain::donorTreesStage`, `Chain::rebuildLiveForest`).

Design notes: docs/design/forest-combiner.md for the hierarchy,
multiplier-combiner.md for the amplitude family, and
interaction-constraints.md for containment.

## Tree moves

`src/bartcore/moves.hpp` holds five structural moves: birth/death, change,
swap, perturb and rule_gibbs, the conjugate Metropolis-Hastings proposals and
their acceptance ratios, as free functions templated on
`IntegrableLeafModel`. `metropolisJumpForTree` (a free function in
moves.hpp, called from `Chain`) is the per-iteration, per-tree entry: it
draws a step type (`StepType::birth/death/swap/change/perturb/ruleGibbs`) and
dispatches to the corresponding move function. Swap, perturb and rule_gibbs
all ship at probability 0. Swap - most of its proposals are invalid and never reach
the acceptance step, and dropping it changed little at forests of 75 trees
and more - is the only move that rotates a child's rule up the tree, so a
single-tree fit wanting to cross between rootings sets it positive through
`dbartsControl(proposal.probs = )`. Perturb moves one interior node's
ordinal cut by a single grid position, keeping its split variable and the
tree's shape; it ships at zero pending a benefit measurement
(docs/design/perturb-move.md).
Rule_gibbs replaces the split rule at a nog node - an interior node whose two
children are both leaves - with an exact draw from that rule's own full
conditional over the available ordinal variables and their admissible cuts,
at acceptance one, on constant, linear and variance leaves; it ships at zero
pending a benefit measurement (docs/design/nog-gibbs.md). All five structural
probabilities exactly zero freezes the structures: [`Chain::run`](../src/bartcore/chain.hpp)
reads [`structureIsFrozen`](../src/bartcore/moves.hpp) once per forest, on
that forest's own mixture or else the control's (`MoveSettings`, installed
by `Sampler::setMoveSettings`), and skips `metropolisJumpForTree` for every
tree of a frozen forest, mean or variance, so no move is proposed and none of its randomness is drawn, while
leaf values, sigma and the family's latents keep sampling - a fitted forest
re-sampled as a fixed basis.

A candidate branch that would leave a leaf no row reaches is refused
(`Tree::leafIsEmpty`, [`resolveEmptyLeafVeto`](../src/bartcore/moves.hpp)):
comparing a (current, proposal) pair, the branch holding an empty leaf takes
`-HUGE_VAL` outright, and otherwise the comparison runs on the finite
log-likelihoods as usual. Emptiness is membership. A leaf whose members all
carry zero weight, or are all switched off by the active-row mask, is an
ordinary leaf that no likelihood term reaches: it scores 0 and its value is a
draw from the prior, so the set of trees a chain may hold does not depend on
the weights or the mask (docs/design/empty-leaf-veto.md).

The prior draws condition on the same event. `Chain::drawTreeFromPriorOnce`
(chain.hpp) draws one tree from the tree prior and says whether the sampler
would hold it; `sampleTreesFromPrior` redraws a tree until it is held, and
`Chain::sampleHyperparametersFromPrior` - the bridge's
`bartcore_sampleHyperparametersFromPrior`, which only `samplePriorPredictive`
calls - draws k, the family's hyperparameters and, under DART, the split
weights with every tree, the whole redrawn, weights included, while any tree
is refused. That joint draw is made first, in calls of a bounded number of
attempts, and a call that accepts none draws nothing else, so the draws do not
depend on how the attempts are divided into calls. The weights' prior the
sampler runs is the stated Dirichlet times the probability that every tree is
held, which a redraw of one tree at fixed weights would leave out.

Rules themselves are typed by column: ordinal rules compare a code against a
threshold, categorical rules test a bit of a direction mask. Masks up to 63
categories live inline in the rule's 64-bit word; wider ones store an offset
into a per-tree mask pool (`Tree::maskPool`, compacted between moves once
garbage passes a high-water mark), machinery that turns on only when some
column has more than 63 categories (`ColumnStore::hasPooledCategorical`).
Both kinds share one word, so bit 63 doubles as the missing-value direction
flag for either.

## One sweep

`dbartsSampler$run` (R/dbarts.R) calls `bartcoreSamplerRun` (R/bartcore.R),
which `.Call`s `bartcore_run` (`src/R_interface_bartcore.cpp`). The bridge
calls `run` on the `SamplerBase` it holds, which is `Sampler::run`
(sampler.hpp) and hands each chain to `Chain::run`
(chain.hpp). One iteration of `Chain::run` is:

1. The per-sweep hook, if one is set: where a caller changes conditioning
   state between sweeps ([Callbacks and errors](#callbacks-and-errors)).
2. On a logistic or negative binomial fit of constant leaves with a drawn `k`
   whose prior scale is finite, with probability one quarter, the collapsed
   rescaling move (`drawCollapsedRescale`): the occupied leaves multiplied, and
   `k` divided, by one factor from its conditional with the latents integrated
   out. It reads the offset the hook leaves and no latent, and step 3, at the
   scaled fit, completes it, so a cancel inside that draw puts the move back
   with it; elsewhere it draws nothing. [collapsed-scale-move.md](design/collapsed-scale-move.md)
   has the fits it covers.
3. Draw the response family's augmentation variables
   (`ResponseModel::refreshLatents`) against the combined fits as the previous
   sweep left them: the ordinal cutpoints then z, the negative-binomial shape
   then omega, the Student-t lambda then nu, probit z, the Polya-Gamma
   precisions, an aft sampler's imputed times. A family that augments nothing
   draws nothing here, and the combined fits are formed only for one that
   draws. Drawing before the trees is what lets a change made at step 1 reach
   this sweep's trees whether the caller's own step reads the latents or
   integrates them out.
4. Read the family's working response and weights pointers again, and
   invalidate the vector-leaf statistics where the weights vary per sweep.
5. Under a variance forest, form the mean weights `w_i / s^2(x_i)`
   (`formMeanWeights`); the global sigma stays fixed at 1.
6. When a forest's `treeShift`, its own or else the control's, is `"always"`, or `"auto"` (the default) and that forest's
   structural mixture is frozen, draw the constant-leaf forest's level shift
   (`drawLevelShift`): a constant added to every occupied leaf of a tree, the
   constants summing to zero across the forest's trees, leaving the fitted
   function unchanged. It runs ahead of every channel the rest of the sweep
   writes; the mixture is read once per forest here and reused by step 7's
   frozen skip, and a forest that skips consumes no generator draw. Then,
   on a single constant-leaf probit forest with a drawn `k`, the probit
   rescaling step (`drawForestRescale`): the active latents, drawn at step 3,
   and occupied leaves multiplied, and `k` divided, by one factor from its
   exact conditional, `totalFits` scaled with them under the cache rule
   above; elsewhere it draws nothing.
7. For each forest in turn, and for each of its trees: roll the running
   residual so `treeY` holds the response net of every other tree's current
   fits, propose one move with `metropolisJumpForTree` and accept or reject
   it, then draw the tree's leaf values and write its fits
   (`sampleParametersAndSetFits`). A multi-forest chain asks the combiner for
   this forest's own response and precisions first. Where rows of large totals
   took gamma latents at step 3
   ([`GammaRowSet`](../src/bartcore/gammarows.hpp),
   [large-totals.md](design/large-totals.md)), the whole loop is one
   proposal: a `TreeBlock` copies the trees, their leaf tables and the total
   fits before it, one uniform after it keeps or refuses it, and a refused
   sweep, one stopped or one that ran out of memory goes back to the copy. A
   refusal also turns the order in which the forest's trees are visited
   (`Forest::direction`). Each forest's loop is a proposal of its own, and so
   is step 9's draw of each forest's amplitudes. A multinomial sampler's
   per-forest latents and a coupled forest's per-forest glue draw sit inside
   this loop, not at step 3. Rebuild the forest's
   `totalFits` once the tree loop ends (`finalizeTotalFits`; every 100th
   sweep, by summing its trees, `rebuildForestTotalFits`).
8. Where sigma is a free parameter, draw it (`drawSigma`), against the
   combined fits formed again after the trees.
9. Draw the combiner's glue and its post-combine move; sweep the variance
   forest against the mean residual (`sweepVarianceForest`); draw each
   forest's `k` and, under DART, its split weights.
10. Record the sample if this iteration is a kept one, and call the per-draw
    callback.

Every draw there reads the chain's own generator. Two optional host hooks
run inside the loop, a per-sweep hook before each iteration (step 1) and a per-draw
callback at each kept draw (step 10); [Callbacks and errors](#callbacks-and-errors)
covers both.

## ColumnStore

`src/bartcore/data.hpp` defines `ColumnStore`, the predictor container every
chain in a sampler shares; chains read it and never mutate it directly. Its
governing idea is that the engine owns quantized codes rather than raw
predictors: `std::vector<xint_t> codes` (`xint_t` is `std::uint16_t`) against
per-column cut points, with the store the sole owner of cut construction and
re-quantization. docs/design/data-store.md is the standing reference for the
cut grid, the code blocks, the source descriptors, the borrowed view's value
channels and the mutation transaction. A cut grid holds each point once;
[cut-grid.md](design/cut-grid.md) has that rule and where the splits on a
replaced grid go. The grid and its weights are the store's: a state
installed into a live sampler goes onto them and writes neither
([install-surface.md](design/install-surface.md)). Four facts bear on the rest of this
document:

- A column is `numeric`, `categorical` or `orderedFactor`, but rules, scans,
  masks and the flat replay branch on the derived predicate
  `splitsBySubset(j)` rather than on the kind.
- A factor column of either kind keeps no doubles on either side. A leaf model
  reads its covariates through `rawColumn`, which serves a column however it is
  stored; a dense build keeps copies of them (`gatheredRawValues`).
- A CSC-built column at or below 20% nonzero density
  (`sparseDensityThreshold`) takes a rank-bitmap representation; a denser one
  densifies into `codes`. A dense build never takes rank-bitmap storage,
  however sparse its values.
- `hasMissing[j]` gates the extra missing-direction draw in rules; a reserved
  code marks a missing cell.

None of this is arena-allocated; every array is an ordinary `std::vector`
sized at build or mutation time.

## The mutation surface

The contract that lets BART sit inside a larger sampler - predictors,
response, offset and weights swappable between MCMC iterations - is
implemented on `bartcore::Sampler<L>` (`src/bartcore/sampler.hpp`) and
exposed through `SamplerBase`; docs/design/bart-as-a-component.md states which
mutations are legal when. Three kinds:

- **Response-side** (`setResponse`, `setOffset`, `setWeights`, `setSigma`):
  passed to the response family; no tree structure changes, and a length
  mismatch fails before any state does. `setResponse` and `setOffset` keep
  the response transform - the location and scale that map the response onto
  the tree prior's scale - as it was at creation unless `updateScale` is set.
  That transform is the sampler's, held apart from each chain's and moved by
  creation, `updateScale`, `setResponseRange` and `setData` alone; a state
  install never moves it.
  When it is set under a variance forest, the variance forest's prior and its
  current surface are restated in the new working units as well, so the chain
  matches one created on the new response.
- **Whole-data replacement** (`setData`): predictors, response and
  optionally weights, offset and test rows, with a possibly different number
  of observations. It first checks every factor cell of the replacement and
  of any test matrix against each column's fixed level table, and refuses the
  whole call, leaving the sampler untouched, if any cell is not a known
  level, or if a leaf covariate standardization it derives finds its rows in
  the likelihood holding one value of a covariate (rule 9 of
  [response-scale-rows.md](design/response-scale-rows.md)). Past those
  checks it is not transactional: the cut points, the leaf
  covariate standardization and the response transform are each derived
  again, kept or taken from the host's record (`DataReplacement`); a split on
  a column whose grid changed moves to the nearest new cut, or by position
  where a derivation says so, and any subtree left empty or invalid
  collapses. A transform that moves re-anchors a variance forest with it.
- **Predictor-side** (`setPredictor`, `updatePredictor`, and the
  per-observation session API): transactional, with three outcomes -
  `enum class PredictorUpdateResult { accepted, rolledBack,
  invalidCutPoints }`. Both ways visit only the trees the change can reach:
  those that split on a column it names, and every tree where a linear leaf
  reads one. With `forceUpdate` set, every chain force-refreshes those
  trees, collapsing any split that would empty a leaf into its parent
  with an effective-observation-weighted parameter merge, and the call always
  returns `accepted`. Without it, `revalidateAllChains()` first asks of every
  such tree of every chain whether the new values reach each of its leaves,
  and writes no map, leaf value or fit until all have passed; on failure the
  store's snapshot goes back, with any split the check moved. A
  quantile-mode cut refresh that would induce fewer cuts than an existing
  split needs is rejected before any mutation happens. The snapshot and
  rollback mechanics are [Predictor mutation transaction](design/data-store.md#predictor-mutation-transaction).
- **Per-observation updates** use a `PredictorUpdateSession`
  (`beginPredictorUpdate`/`updatePredictorPerObservation`): stage one
  observation's leaf moves against running per-leaf occupancy counts, test
  validity, then commit or skip, with one fits rebuild at the end rather
  than one per observation. `updatePredictorPerObservationJointly`
  (facade.hpp) sweeps several samplers sharing an index-aligned column in one
  randomized scan order, installing an observation everywhere or nowhere so
  their fits never diverge.

The predictor-side transactions are all-or-none across every tree of every
chain: validation runs over the whole sampler before any chain's fits are
rebuilt.

## Tree storage forms

Four representations, used for different purposes. `Tree` and `FlatNode` are
the two encodings; `SamplerStateData` and the wire format are aggregates
built on top of `FlatNode`.

- **Live**: `Tree` (`src/bartcore/tree.hpp`) is a flat arena -
  `std::vector<Node> nodes`, children allocated as adjacent pairs so
  `rightChild == leftChild + 1` always holds. A `Node` carries its `Rule`,
  how many rows it holds, a mark that names that set of rows, and, for scalar
  and function leaves, the constant-leaf sufficient statistic. Which rows they
  are is held once, in the forest's map of rows to leaves
  ([`Forest::leafOf`](../src/bartcore/combiner.hpp) and
  [`VarianceForest::leafOf`](../src/bartcore/chain.hpp), each a
  [`LeafMap`](../src/bartcore/leaf_map.hpp)): one byte a row and tree, four once
  a tree of the forest passes 256 nodes. A move finds the rows under its node in
  the map, listing them where it must in scratch the chain lends each tree in
  turn ([`MappedRows`](../src/bartcore/tree_rows.hpp)), and writes the map only
  if it is kept. What a linear leaf keeps of its rows from one sweep to the
  next, their cross-products, is keyed by the node's mark
  ([`LeafCache`](../src/bartcore/leaf_cache.hpp)). A constant or linear leaf's
  sums of the residual are taken by leaf in the pass that forms it
  ([`rollPass`](../src/bartcore/chain.hpp)), so that their rows need no listing;
  a variance leaf's are those of the squared residual over the other trees'
  product, which rolls from tree to tree by a multiplication
  ([`SquareRolled`](../src/bartcore/rowpass.hpp)).
  Where the residual is held in single precision that pass is single
  throughout: leaf values, weights, and sums of 2,048 rows at a time
  ([`singleSumRows`](../src/bartcore/rowpass.hpp)), added to totals in double. A
  move sums its leaves in the same order, in either precision, so a leaf's sums
  are the same to the bit whoever takes them. In single a set of leaves is scored
  less one leaf of its own total
  ([`logLikelihoodForBranch`](../src/bartcore/moves.hpp)), so a decision does not
  hang on the digits that rows summed in other groups part in.
  A linear leaf's rows are listed all the same where its cross-products do not
  stand, a logistic fit's changing with every sweep, and where it is drawn from
  the square-root factor
  ([`LinearGaussianLeaf::readsRows`](../src/bartcore/model.hpp)).
- **Flat**: `FlatNode` is one node of a pre-order-flattened tree - an
  ordinal cut point, a categorical direction mask (inline or pooled, tagged
  by `FlatKind`), or a leaf parameter - replayable against raw predictors
  without the `ColumnStore` that quantized them. It is the one format shared
  by saved-tree storage (`keepTrees`), external reporting (`getTrees`) and
  state serialization.
- **State**: `SamplerStateData` (sampler.hpp) is the whole sampler's
  in-process serializable state - one `ChainStateData` per chain, itself one
  `ForestStateData` per forest, plus the store's cut points and the
  saved-tree write cursors. `stateFormatVersion` is 1, as is
  `minReadableStateFormatVersion` (`src/R_interface_bartcore.cpp`); blocks
  are read by name and an absent optional block is defaulted, so adding one
  bumps neither number - an older reader ignores the name it does not know,
  and a newer reader defaults it when an older state omits it. A state holds
  the chain and not the model: no leaf scale, and sigma, k, the Student-t df,
  the negative-binomial shape and the DART concentration only where the
  sampler draws them, each installed only where the recipient does. It
  records the response transform its values are stored in, and a chain stored
  in other units than the sampler's is converted into them ahead of the
  install; [A saved state holds the chain, not the model](design/state-not-model.md#a-saved-state-holds-the-chain-not-the-model)
  has the inventory. Restore is
  semantic, not bitwise: a restored chain finds each row's leaf again from
  tree structure and cut points and `totalFits` by summing tree fits, and
  restates the residual prior - a variance forest's included - on the
  restored response transform, so it continues equivalently but not
  bit-for-bit.
- **Wire**: what actually leaves the process. `storeState`
  (`src/R_interface_bartcore.cpp`) flattens `SamplerStateData` into a
  struct-of-arrays SEXP that `setState` reads back, one list per chain, whose
  node values ride a RAWSXP at 8 bytes per node, so an inline categorical
  mask's bit pattern survives verbatim.

## RNG architecture

Every chain owns its own Mersenne Twister (`ext_rng*`), created by
`SamplerBuild::makeGenerators` (`src/sampler_build.cpp`) at construction,
a single-chain sampler included. Seeding is the only place a chain's stream
meets R's. With an explicit `control@seed`, a separate seed generator seeded
from that value hands each chain its seed, so a single-chain run with seed S
reproduces chain 0 of any multi-chain run with the same seed. Without one,
the chain seeds are drawn once from R's stream (`drawChainSeeds`, inside a
`GetRNGstate()`/`PutRNGstate()` bracket), so a prior `set.seed()` determines
them.

After that, nothing a sampler does advances R's stream. Sweeps, prior draws,
grow-from-root and the
per-observation update's scan order all draw from the chains' generators (the
scan order from chain 0's), so their entries carry no such bracket. The one
other bridge entry that draws from R's stream is `dbartsDrawLatents`, which
draws a family's augmentation variables for a caller's fit rather than for a
sampler; its logistic and negative-binomial draws take one number of the
stream, the seed of a generator made for the call.

## Threading model

`Sampler::run` (sampler.hpp) runs chains on as many threads, the caller's among
them, as `numThreads` and the chain count allow. While running, a chain reads the
shared `ColumnStore` but never writes it, never touches another chain, and
writes no process-wide state: of R it calls only `pnorm`, `dnorm` and
`qnorm`, which are pure arithmetic, and no C library function that writes
state (`lgamma`'s `signgam`, for one); the per-sweep hook it calls on its own
thread reaches that chain alone, so results are bitwise identical at any
thread count. R's routines that can reach `lgamma` (`qt`, `qchisq`) run on
R's thread, at construction and in setters. tests/cpp holds the rule three
ways: its signgam-free target refuses a `dbarts.so` that imports a log-gamma
writing `signgam` or reads `signgam` itself, which cannot see inside libR; its
model suite checks that `pnorm`, `dnorm`, `qnorm` and the engine's t density
leave `signgam` alone at the arguments a chain passes; and its
ThreadSanitizer job runs two chains on two threads through the paths that
take a log-gamma or a t density (the variance forest's moves, the negative
binomial and Student-t log-likelihoods, the latter at a fixed df of 3.5),
which on Linux, where the sanitizer intercepts `lgamma`, reports a write on
any path its suites reach. Two execution paths across chains, and one pool
inside a chain. On either path across chains the calling thread polls for an
interrupt once before any chain draws, so every run is polled however short,
one of no sweeps included. In the R package a poll asks R only where 50 ms have
passed since it last did
([`userInterrupted`](../src/host_r.cpp)), so a loop of short runs does not pay
for the question at each one and still stops within about that time. The
setters a user's own sampling loop calls hold interrupts, with
[`holdInterrupts`](../R/utility.R), while the engine takes a value and R records
it, so that neither is left with the old one.

A prediction, `$getTrees`, the draws from the prior and `$growFromRoot` are handed
the same poll and ask it once some 65,000 rows have been routed
([`InterruptPoll`](../src/bartcore/model.hpp)). Told to stop, they leave the engine
by an exception, [`Interrupted`](../src/bartcore/interrupted.hpp), once every thread
is done; a run returns `true` instead, having other ways to stop early. On several
threads all three - a run, a prediction and a grow from the root - go through
[`runWorkers`](../src/bartcore/sampler.hpp), which polls on the calling
thread, between pieces of its own share of the work and as it waits for the
rest. The poll answers no on any other thread, since a flat-API prediction may be
called from one. The two paths of a run:

- **Inline** (one worker or fewer): chains run sequentially on the calling
  thread; progress prints directly and the interrupt poll runs between
  sweeps, throttled to roughly every 100ms.
- **Worker threads** (more than one): each of W workers runs every W-th
  chain. The calling thread is one of them, and the sampler keeps the others from
  run to run
  ([`KeptWorkerPool`](../src/bartcore/workers.hpp)), a grow from the root using
  the same. A prediction uses them where there are as many as it wants, and
  otherwise starts its own and ends them with the call, so that it leaves a
  sampler with the threads it had. A fit's sampler lets them go once it has run
  (`Sampler::releaseThreads`), since a session may keep many fits. Where the
  system refuses a thread, the calling thread runs every chain. The other
  threads never call into R, so progress lines are queued (`QueuedProgressSink`)
  for the main thread to print, and cancellation is an atomic flag the main
  thread sets after polling for an interrupt. It does both roughly every 100ms,
  between the sweeps of its own chains and, those done, as it waits on a
  condition variable the last chain signals, so the call returns as soon as the
  chains finish. Were the main thread only to wait, with a thread more in its
  place, it would still hold its core when it woke the others, and two of them
  would share one. On POSIX platforms `SIGINT` is blocked in the other threads,
  so a Ctrl-C reaches only the main thread, whose poll turns it into a
  cooperative cancel rather than an R longjmp across threads.
- **splitTestRows** (`chain.hpp`): the one pool that runs inside a chain
  during sampling rather than across chains - a
  [`WorkerPool`](../src/bartcore/workers.hpp) fanning the test rows across this
  chain's share of the sampler's threads, as many as the work is worth
  ([`threadsFor`](../src/bartcore/workers.hpp)). The chain's first split starts
  it and the chain keeps it, asleep between jobs, so that a loop of one-sweep
  runs starts no threads. A forked child has the pool without its threads, so
  there it is let go unfreed and the next split starts another
  ([`KeptWorkerPool`](../src/bartcore/workers.hpp)); where the system refuses a
  thread, the chain's own does all the rows. Each worker takes a range
  of the rows through every tree that changed since the last recorded sweep,
  noting the leaf each reaches (`TestLeafMap`,
  `test_leaf_map.hpp`; the map itself, a byte a row a tree as the training
  rows' is, `leaf_map.hpp`), then sums the range's fits.
  General within-chain parallelism is deliberately not used
  (docs/design/within-chain-threading.md); this pool is the one sanctioned
  exception, because it is RNG-free and output-disjoint, and so bitwise
  identical at any thread count.

**Prediction** (`Sampler::predictColumns`, sampler.hpp) mirrors `run`'s
worker-thread design: a per-call `n.threads` partitions the (chain, draw)
work list across a `std::thread` fan-out with no cross-thread reduction, so
replay is bitwise identical at every thread count, one included, where a small
replay stays (`threadsFor`). `numThreads = 0` means the sampler's own thread count
(docs/design/threaded-predict.md). The draws go straight into the caller's array,
a draw's values side by side or, as a fit's `predict` methods ask, a value's
draws ([`DrawLayout`](../src/bartcore/draw_order.hpp)): a worker then keeps a few
draws and writes them out together, as a fit's run does, so no second array is
held. Linear leaves take the new rows a block at a time and standardize only a
block's covariates.

## Callbacks and errors

**Per-sweep hook.** A `SweepHook`, a `SweepCallback` function pointer and its
context, passed to `Sampler::run` as `onSweep`, fires before every sweep of
every chain on the thread that runs the chain - the calling thread, or a worker
where there are more - after the cancel check. It receives a `ChainView` of that chain
alone, whose two writes set the chain's offset with the response transform
held and its sigma, so the code that runs the BART sampler inside a larger
sampler changes conditioning state between sweeps without a round trip. Its
one draw, `drawSharedLevelShift`, trades the forest's level against a
Gaussian level the caller holds: from the caller's factor on that level it
draws the shift along the orbit from the chain's generator, moves the
occupied leaves and `totalFits` up and the chain's offset down by it, and
returns it for the caller to lower its own level by
([level-shift-capi.md](design/level-shift-capi.md)). The
sweep draws nothing before the hook, and its first draws, the collapsed
rescaling move where that applies and then the augmentation variables, read
the state the hook leaves, so every change made there reaches them, and
`getLatents` called there returns the previous sweep's values; which changes
are legal there is docs/design/bart-as-a-component.md's subject. A nonzero
return stops the run as a per-draw callback's does, and an exception that
leaves it ends the run as a chain's does. The one bridge entry
that installs an R closure, `bartcore_runWithCallback`, adapts it through the
hook's context, evaluates it under `R_ToplevelExec`, refuses more than one
chain, so the closure runs on the calling thread and reaches the sampler
through its R methods rather than the view, and refuses a result buffer not
of its channel's type and length. A flat C API entry called on the sampler
from the closure is refused, where the R method beside it works (Errors,
below). Its buffers' strides are
fixed when the run starts, so a closure whose `setData` or test-predictor
call changes the number of observations or test observations stops the run
with an error; one that keeps both is legal, as between sweeps. No function
in dbarts calls it; it is kept as the entry host packages build on when they
move work into per-sweep callbacks, for example to keep memory down.

The C API's sweep hook, registered through `dbarts_sampler_setSweepHook`,
fires on runs through `dbarts_sampler_run` only. The bridge's
`ShippedSweepHook` holds it with one offset buffer per chain, allocated at
registration, and hands the compiled function a `dbarts_chain_view` filled
on the chain's own thread, whose operations, function pointers rather than
entries of the API list, copy into that chain's buffer, set its sigma or draw
the shared level shift into that buffer, and return a `dbarts_status`. Once a hook is registered the run entry sizes every
chain's level-shift scratch before the run, so the draw allocates nothing. The engine tracks the
sampler-wide offset each install hands every chain
(`Sampler::chainsHoldOwnOffsets`, `Sampler::restoreSharedOffset`): a
sampler-wide `setOffset` or `setData` puts every chain back on it, clearing
the hook restores it, and a re-derivation of the response transform while a
chain holds its own is refused, since no one response transform fits chains on
their own offsets. A copy, a stored state and the R object's data carry the
sampler-wide offset only.

**What the C API sets shows in R.** `dbarts_sampler_setResponse`,
`dbarts_sampler_setOffset` and `dbarts_sampler_setTestOffset` write no R
object. They mark the holder (`FlatSets`), and the reads of the data's values,
the sampler's `data` field and `storeState()`, ask for the marked values first
(`takeFlatSets`) and copy in those in force.

**What a kept draw holds beside its trees.** `predict()` replays the trees a
sampler keeps, and multiplies, cuts or draws around them with sigma, the
Student-t degrees of freedom, a count model's shape, ordinal thresholds and
the forests' amplitudes. A fit stores those of its own run only, and a later
`$run()` puts other draws among the kept ones, so the holder keeps them too
(`KeptDraws`), written by the engine's draw hook on every run, from R or from
C, in the slot that holds the draw's trees. `withKeptDraws` puts them in the
place of a fit's own where trees are replayed, and a stored state carries them
(its `keptDraws` attribute). A fit's own values and training fits stay as they
were made.

**Per-draw callback.** Two forms reach one engine hook. A compiled function of
the shipped `dbarts_draw_callback` type is registered through
`dbarts_sampler_setDrawCallback` in the C API. From R, the `callback`
argument of `bart` and the sampler's `run` takes a compiled fit callback, the
C++ `dbarts_fit_callback`, as an external pointer from
`RcppXPtrUtils::cppXPtr` or `dbarts_makeFitCallbackPointer`. The bridge
checks the pointer before anything is built (`checkFitCallbackPointer`) and
wraps it for one run (`FitCallbackRun`), which hands it the draw and the
draw's slot in a values array the run returns and the fit keeps as `callback`.
Either fires once per kept draw, on the thread running that chain - the calling
thread, or a worker where there are more - and sees each channel the fit carries
that the run stores or the registration names (`DrawHook::channels`; the R
route names those in `callback.channels`, every one by default):
`Sampler::run` gives each named channel the caller leaves unstored one draw
of scratch per chain, and a channel neither stored nor named is null and not
computed, the log-likelihood included. `dbarts_draw` carries the
chain's latents, null where the family augments none, and its sigma is NaN
on a sampler with a variance forest, which reports the variance channels
instead. A nonzero return stops the run: on the C route a positive one
deliberately (`DBARTS_STOPPED`) and a negative one as the callback's failure
(`DBARTS_CALLBACK_FAILED`; docs/design/per-draw-callbacks.md); on the R route
either is a failure, which the run raises as one R error naming the chain and
the draw. Which callback stopped the run, on which chain and with what value is
the engine's record of it (`CallbackStop`), of the lowest chain where several
did.

**Errors.** The engine reports every error as a C++ exception. Every `.Call`
entry is registered through one guard (`GuardedEntry`) that catches it,
leaves the handler, and only then raises the R error, so no R longjmp
crosses an engine frame and no exception reaches R's own frames. Every flat
C API entry is a body under a guard of its own (`Guarded`, src/C_interface.cpp),
which turns what the body throws into a `dbarts_status` and keeps its message for
the thread (`dbarts_lastErrorMessage`), so neither an R error nor an exception
reaches a consumer's frames. What each entry is - one that answers a value, makes
a sampler, takes one, runs it or reads its facts - is stated once beside the
bodies (`EntryKind`). The guard refuses an entry called on a sampler during its
own run, in every build and on any thread, reading `Sampler::isRunning` (one
relaxed load), with `DBARTS_INVALID_ARGUMENT` and nothing done. The one that
answers then is `dbarts_sampler_getInfo`, from the facts the holder noted as the
run began, since chain 0 writes what the live ones are read from; so every run of
a held sampler starts through the holder (`dbarts_sampler_t::run`).
`unwindProtect` runs its closure under the same conversion, since
`R_UnwindProtect` is a C frame of its own. An entry that must act between
the failure and the raise (hand back R's stream, release a sampler left
part-way, word the message) catches for itself first. A draw callback or a
sweep hook of the C API is called inside `CallbackGuard`. A C++ exception that
leaves it is caught at the call, on every thread, and kept for its chain, and the
run ends with `DBARTS_CALLBACK_FAILED` and the exception's words. An R error it
raises can be caught only on the thread that entered the run, which runs every
chain of an inline run and a share of them otherwise: there the call is made under `R_UnwindProtect` (src/host_r.cpp), which turns the
jump into a C++ unwind through the engine's frames (`PendingJump`), and the guard
resumes the jump once they are gone, so R's own error arrives. A run's warnings
are issued after the guard's last handler too, since a warning can be an error.
On a worker thread the callback must not raise; it returns
nonzero instead. The R route's fit callback may raise no R error on any
thread: its wrapper is `noexcept`, catches what the callback throws, and
records the first failure per chain for the run to raise once every thread is
done. A run that stops early - an error, an interrupt, a nonzero
return, a sweep closure's stop - does not advance the sample cursor and
drops the saved trees it wrote: the store keeps the earlier runs' draws in
the slots no chain of the stopped run began writing, and the sampler stays
usable for a later run. An allocation that fails mid-sweep re-sums each
forest's fits from its trees before the error leaves the engine, so the
chains run on from there.

## Reproducibility contract

The engine's arithmetic is written for multiply-add contraction within one
expression (`-ffp-contract=on`), clang's default: a product named before
an add is never fused into it, and every copy of an inline function rounds
alike. The reference build and tests/cpp compile with that flag, all but
src/external/pnorm.c, which takes R's own flags so that its values are those
of R's library; shipped builds keep the compiler's default, so an exact test
never constrains them.
The promises below hold in full on the reference build, on tests/cpp, on
clang builds, and on builds for a target with no fused multiply-add.
GCC's default for a target that has one (aarch64, x86-64 at
`-march=x86-64-v3`) fuses across statements and decides per copy. A GCC
build there promises less: within the build, the same seed gives the same
draws; but two code paths that share arithmetic - a dense and a mapped copy
of one prediction, a SIMD kernel and its scalar twin - may differ by an ulp,
and so may the draws that follow. [`buildInfo`](../R/buildInfo.R) reports
the rule a build has as `fp.contract` (`"on"`, `"off"` with no fused
multiply-add, `"fast"`), and the R tests that compare two code paths
bitwise run only where it is not `"fast"`.

Within one host, the same seed gives bitwise-identical draws whichever SIMD
instruction set the runtime dispatch selects. That holds by construction:
the dispatched passes over vectors are elementwise (vector add and
subtract, AXPY, a constant added or filled in), and a sum has a fixed order,
whatever adds it. A leaf's rows are spread over several sums by their number
([`NodeSums`](../src/bartcore/rowpass.hpp)), so the loops of
[leafLoops.h](../src/include/misc/leafLoops.h), which a processor with AVX2
takes, add a register's rows at once, each to the sum it has in the plain loop;
the residual sum of squares behind the sigma draw is scalar. The gate is
["C_dbarts_getMaxSIMDInstructionSet"](../inst/tinytest/test-simd.R),
which fits the same data at every forced dispatch level and compares at
tolerance zero. It compares dispatch levels of one binary, so a header
change that moves every level together is caught by the seed-locked
snapshot tests and the equivalence baselines instead. tests/cpp sets
dispatch once, at the host maximum.

A second build mode, `--enable-reference-build` at configure time, is
reported at runtime by [`buildInfo`](../R/buildInfo.R) (mode, compiled
instruction sets, dispatch level, contraction). It fixes contraction as
above, and spreads a leaf's rows over eight sums on every processor, where the
shipped build takes four in double precision on any but arm64
([`sumsPerNode`](../src/bartcore/rowpass.hpp)); on arm64 under clang the two
compile the same code. The seed-locked
snapshot tests and the recorded equivalence baselines are keyed to the
reference build, and exit on the shipped one; [CI](plans/README.md#ci)
says where they run. The snapshots, recorded on arm64 macOS, also run on
x86-64 Linux, where they agree within 2e-13 relative (measured 2026-09-28),
inside their tolerance.

Across hosts the guarantee is never bitwise, for two reasons outside the
engine: the equivalence scenarios generate their data through the platform
libm (the Friedman function calls `sin`), so the inputs already differ in
the last bit between macOS and Linux, and compilers differ in how they
generate transcendental and floating-point code. The equivalence baselines
are therefore recorded and compared bitwise on one machine. On another
host the main corpus is compared statistically only. The BCF and
multinomial harnesses' `--cross-host` mode, run on the reference build,
requires the draws to match within a relative deviation of 1e-8
([`crossHostRtol`](../benchmarks/R/bcf-equivalence.R)); a scenario outside
that bound still passes if a weak statistical comparison cannot tell the
runs apart. A cross-host bitwise mismatch is not a regression.

For kernel work this means: a draw-path reduction is vectorized only in the
order it has, each lane one of a leaf's sums. Another order, or a product fused
on one path alone, breaks the within-host property and turns the gates into a
statistical comparison plus a re-record.

## Further reading

- docs/design/INDEX.md - every design note, with its status.
- docs/design/core-generalization.md - the proposal behind the engine.
- docs/design/data-store.md - the standing reference for the predictor data
  layer and its mutation transaction.
- docs/design/forest-combiner.md, multiplier-combiner.md - the multi-forest
  coupling and the amplitude family.
- docs/design/bart-as-a-component.md - what a host may mutate between sweeps.
- docs/design/interaction-constraints.md - the containment predicates.
- docs/design/empty-leaf-veto.md - the veto, what counts as empty, and its
  stationarity argument.
- docs/design/feature-matrix.md - what each response family and extension
  supports today.
- docs/design/kernel-vocabulary.md - the compiled-kernel contract (`misc.a`)
  the engine dispatches into.
- docs/design/public-surface.md - what the R and C surfaces expose;
  consumer-spec-surface.md - the exported `dbartsSpec()` resolution surface.
- docs/design/pooled-masks.md, sparse-columns.md, mia-missingness.md,
  linear-leaves.md, bcf.md,
  multinomial.md, monotone.md, heteroscedastic.md, grow-from-root.md,
  reduced-precision-storage.md - design and landing notes for each extension
  mentioned above.
