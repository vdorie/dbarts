# BART as a component: the internal contract

Two documents cover the same subject at different layers.
`vignettes/dbarts-as-a-component.Rmd` is the USER-FACING one: worked
composition recipes, which channel an outer block writes and which fit it
reads back. This is the INTERNAL one: what the engine guarantees a driver
loop, which mutations are legal between sweeps and under what predicate, and
what engine state a mutation does not carry. A recipe there is correct only
because a guarantee here holds; a guarantee here is worth stating only because
a recipe there depends on it.

Amended by [pure-c-header](../plans/pure-c-header.md#pure-c-header): the flat C header creates no sampler and
no longer declares the predictor, test-data, weight, active-row, per-forest, state,
tree-extraction or augmentation entries - each is a method on the R sampler object the
handle is now read from. The `retired:` cites below name constructs that are gone; what
this record says about the R and engine sides still holds.

The division of labor it serves is `r-c-division.md`'s principle: R addresses
the conditionals, C++ addresses the integrand. The family this document's
multi-forest clauses describe is `multiplier-combiner.md`'s; its "Surfaces"
and "What this family does not do" sections are the authority on what that
family reaches, and are not restated here.

## 1. The per-sweep driver loop is bitwise identical to a batched run

A host that calls `run(0L, 1L)` in its own loop gets, sweep for sweep, the
draws one `run(0L, N)` would have produced. This is exact, not statistical.
It holds because a sampler built with `control@seed` set carries its own
generator per chain, independent of R's stream, so the sweep boundary is not
a place where randomness enters or is re-seeded. It holds for a single-forest
sampler and for a multi-forest one, on the location channel, on sigma, and on
the per-forest fit and amplitude channels.

Two things it does not survive, both by construction: a thinning that differs
between the two routes (the loop advances by one recorded sample per call, so
`n.thin` must match), and a mutation applied between sweeps, which is the
whole point of driving the loop and is what section 2 governs.

The price is a per-call fixed cost, not a per-sweep one. See "Measured".

## 2. Which mutations are legal between sweeps

Single-forest samplers admit every conduit; the predicates below are all
multi-forest, and all live in the bridge's shared header so the R bridge and
the flat C API cannot state different rules
(`src/R_interface_bartcore_common.hpp`).

`refuseMultiForestMutation` ([`refuseMultiForestMutation`](../../src/R_interface_bartcore.cpp)) fires on a
bare `numForests >= 2` and covers the whole-object conduits, which would
rebuild or reprice forest 0 alone: `bartcore_setData`, `bartcore_setModel`.
It raises, as every helper below does; the flat entries return 0 instead.

`refuseMultiForestResponseMutation` ([`refuseMultiForestResponseMutation`](../../src/R_interface_bartcore.cpp)) is the one multi-forest family
that is opt-in rather than refused. It passes a single-forest sampler
unconditionally, then asks the coupling whether it can express a response
swap at all - `Chain::supportsResponseMutation` ([`Chain::supportsResponseMutation`](../../src/bartcore/chain.hpp)), which is
the combiner's own answer and nothing else. `AmplitudeForestCombiner` returns
true ([`AmplitudeForestCombiner::supportsResponseMutation`](../../src/bartcore/combiner.hpp)); the base `ForestCombiner` and the multinomial
coupling return false, the latter because its response is an n x K count matrix
that no flat conduit can carry, so its refusal names the counts channel
instead. There is no `family_ == gaussian` conjunct: `setResponse` passes
`combinedFits()` rather than forest 0's bare totals, so a latent family
is handed the combined location and not one forest's. The one further clause is
the scale clause: a response or offset swap is admitted only at
`updateScale == FALSE`, which pins the response transform the per-forest leaf
calibrations are stated against. The test is `updateScale != FALSE`, so NA
refuses too; the R5 methods default the argument to FALSE. The weight conduit
has no scale to pin and skips the clause.

`refuseMultiForestWarmStart` ([`refuseMultiForestWarmStart`](../../src/R_interface_bartcore.cpp)) fires on the same
bare `numForests >= 2` and covers ONE initialization, the donor warm start
`bartcore_installForests`. It would ANSWER on a multi-forest sampler rather
than raise: the trees are reassembled from a saved slot while the amplitudes
come off the donor's live chain state, so a slot-sourced install pairs one
draw's forests with another's glue, and nothing validates the result above one
forest - the guard is a recorded open item rather than a model refusal. The R5
method raises its own wording ahead of it (`refuseMultiForestWarmStart`,
[`refuseMultiForestWarmStart`](../../R/bartcore.R)), as does `bart2`'s `warm.start`. The other
initialization, `bartcore_growFromRoot`, carries NO forest-count guard and is
open at every shape: it composes through the combiner inside its own sweep and
its two-forest branch is covered from R and in the component suite. The flat C
API exposes neither, so it needs no arm here. A variance forest is not one of
the counted forests, so a heteroscedastic sampler passes through.

`refuseUndefinedTestFits` ([`refuseUndefinedTestFits`](../../src/R_interface_bartcore.cpp)) closes the
test surface, gated on `numForests >= 2 && !testFitsAreDefined` rather than
on the forest count, so a coupling whose test blend IS defined passes
through. It guards `setTestPredictor`, `setTestOffset`,
`setTestPredictorAndOffset` and `predict` on the bridge. The three flat
entries call no bridge helper: `dbarts_sampler_setTestPredictors` and
`dbarts_sampler_predict` test `testFitsAreUndefined` while
`dbarts_sampler_setTestOffset` tests `isMultiForest`, and all three RETURN
0 rather than raising - a `LinkingTo` consumer gets a status code to check.
The closure is SAMPLER-level: `predict.bart` still blends the per-forest
replay with the stored glue and the caller's own bases (`predictBlend`).

R5 raises its own wording ahead of the bridge for a sampler carrying
amplitudes (`refuseAmplitudeMutation`, [`refuseAmplitudeMutation`](../../R/bartcore.R)), on
`setResponse`/`setOffset` at `updateScale = TRUE`, on `setData`, `setModel`
and `setLeafPrior`. The probe is `!is.null(data@bases)` - a capability test,
deliberately not a forest count, because a K-forest multinomial carries
several forests and no amplitudes.

The predictor surface carries NO multi-forest guard, at any entry, and this is
a decision rather than an omission: the transactional update revalidates every
forest and the variance forest and rolls the whole change back if any leaf of
any tree would empty, and the per-observation session's cell guard caches
every forest pruned to the trees the column can move. So `setPredictor`,
whole-matrix and column-granular and per-observation, is open at every sampler
shape.

**What a mutation does to the latents.** A sweep draws its augmentation variables first, after
whatever the driver wrote between sweeps ([The order](latents-first.md#the-order)), and the mutations draw none: each stores what it
is given and the next sweep draws the latents against it. The driver's outer step is exact whether it
reads the latents through `getLatents` or integrates them out, and `getLatents` between a mutation and
the next run returns the values from before it (a new data object starts them as creation does, and an
aft response leaves a censored row at its new bound). A stored state's latents serve `getLatents` only;
a restore draws none.

## The mutation-legality table

Section 2 above, one row per mutation. "Single forest" and "multi-forest"
are the legality on that sampler shape; "guard" names the symbol that
raises (a dash means no forest-count-keyed guard exists - the mutation is
either open at every shape or gated on something else entirely, noted in
the cell).

| mutation | single forest | multi-forest | guard |
|---|---|---|---|
| `setData` | allowed | allowed for a coupling that owns its counts (multinomial), the data carrying the n x K count matrix and n free; refused otherwise (BCF: its bases are held at the rows they were installed at) | `refuseMultiForestMutation` ([`refuseMultiForestMutation`](../../src/R_interface_bartcore.cpp)) where `!supportsCountsMutation` |
| `installTrees` (donor warm start) | allowed | refused | `refuseMultiForestWarmStart` ([`refuseMultiForestWarmStart`](../../src/R_interface_bartcore.cpp)) |
| `growFromRoot` | allowed | allowed, the combiner composing inside the grow sweep | none, by decision - see the paragraph above |
| `setModel` | allowed | refused | `refuseMultiForestMutation` ([`refuseMultiForestMutation`](../../src/R_interface_bartcore.cpp)) |
| `setLeafPrior` | allowed | allowed as creation takes it: `normal(k = )` on a multinomial sampler, for every category forest, and `forest(sd = )` per forest on an amplitude-coupled one (BCF included); a leaf scale the combiner derives is never written directly | [`Chain::setForestFixedK`](../../src/bartcore/chain.hpp) and [`Chain::setForestMapSd`](../../src/bartcore/chain.hpp); [`Chain::setForestNamedSd`](../../src/bartcore/chain.hpp) still returns false under a combiner |
| `setResponse` | allowed, any `updateScale` | allowed only at `updateScale = FALSE`, and only if the combiner supports it (`AmplitudeForestCombiner`: yes; base `ForestCombiner`, multinomial: no) | `refuseMultiForestResponseMutation` ([`refuseMultiForestResponseMutation`](../../src/R_interface_bartcore.cpp)) |
| `setOffset` | allowed, any `updateScale` | same rule as `setResponse` | `refuseMultiForestResponseMutation` ([`refuseMultiForestResponseMutation`](../../src/R_interface_bartcore.cpp)) |
| `setWeights` | allowed | allowed if the combiner supports response mutation, and then only at `updateScale = FALSE` (`updateScale = TRUE` is refused like the response conduits', as the calibration it would move is pinned); a multinomial sampler takes whole counts at either, deriving nothing | `refuseMultiForestResponseMutation` ([`refuseMultiForestResponseMutation`](../../src/R_interface_bartcore.cpp)) |
| `setSigma` | allowed | allowed, but only where the sampler has a free sigma to set: refused under a variance forest and off gaussian/aft, which takes out a K-forest multinomial (it marks itself `logistic`, ["family_ = ResponseFamily::logistic"](../../src/bartcore/chain.hpp)) and a probit BCF | none forest-count-keyed; `refusePinnedSigmaChange` ([`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp)) gates on the family and the variance forest |
| `setPredictor` | allowed | allowed, whole-matrix, column-granular and per-observation alike | none, by decision - see the paragraph above |
| `updatePredictor` (column-granular, per-observation, joint) | allowed | allowed | none, by decision - see the paragraph above |
| `setForestBasis` | refused - no amplitudes to install into | allowed, the SOLE basis-mutation route, at any forest and any width | none forest-count-keyed; capability probe is `totalAmplitudes()`, and a zero total is the refusal |
| `setForestWeights` | refused - no amplitudes to install into | allowed for a combiner that carries per-forest weights (BCF); refused on model grounds for a K-forest multinomial mask, which is global instead (`setActiveRows`) | none forest-count-keyed; capability probe is `supportsForestWeights` |
| `setTestPredictor` / `setTestOffset` / `setTestPredictorAndOffset` | allowed | refused unless the coupling's test blend is defined (BCF: no; K-forest multinomial: yes) | `refuseUndefinedTestFits` ([`refuseUndefinedTestFits`](../../src/R_interface_bartcore.cpp)) |
| `predict` (combined) | allowed | refused unless the coupling's test blend is defined (BCF: no; K-forest multinomial: yes) - the test-input surface's rule | `refuseUndefinedTestFits` ([`refuseUndefinedTestFits`](../../src/R_interface_bartcore.cpp)) |
| `predict` (per-forest) | refused - no per-forest fits to report | allowed only where the coupling composes through amplitude glue, which is the REVERSE of the combined rule (BCF: yes; K-forest multinomial: no) | `bartcore_predictPerForest` ([`bartcore_predictPerForest`](../../src/R_interface_bartcore.cpp)) raises on `!forestReportingIsDefined`, overridden true by `AmplitudeForestCombiner` alone ([`AmplitudeForestCombiner::forestReportingIsDefined`](../../src/bartcore/combiner.hpp)) |

## 3. What engine state does not carry, and who reinstalls it

The engine RETAINS the pointer it is handed for the raw conditioning vectors
- response, offset, test offset, case weights, per-forest weights - which the
caller owns and must keep alive; retired: ["RETAIN the pointer they are handed"](../../inst/include/dbarts/dbarts.h) states
which setters retain and which borrow for the call alone. It holds no
predictor matrix at all: predictors quantize into owned integer codes and the
raw is borrowed for the build or re-quantize call only.

What it DOES own is the derived state a mutation cannot regenerate: the
quantized cut grid, the pinned response transform (gaussian's offset-adjusted
min and max), the tree structure, and the rng position. A response, offset,
weight or sigma swap leaves all four untouched. `updateScale = TRUE` rebuilds
the transform and re-anchors sigma and the variance prior through it, which is
exactly why it is refused wherever a per-forest or variance-forest calibration
was stated against the old one.

The serialized state carries the derived quantities and NOT the raw ones. It
holds forests, sigma, the transform's endpoints, latents, cut points, DART
state, rng position and the amplitudes; it holds no y, weights, offset,
per-forest weight or active-row mask. So a re-created sampler must be given
them again, and who does that depends on the layer:

- The R5 sampler mirrors each raw vector onto its `data` object as the
  mutation lands (`data@y`, `data@offset`, `data@weights`, `data@x`,
  `data@bases`), so re-creation re-supplies them by construction, and mirrors
  the per-forest weight and the active-row mask on R5 fields that
  `getPointer`, `setState` and `copy` re-apply afterwards
  ([`reapplyForestWeights`](../../R/dbarts.R), [`reapplyActiveRows`](../../R/dbarts.R)). There is no
  treatment slot: a Bayesian causal forest's z rides `data@bases` as forest
  2's basis, and moves only through `$setForestBasis`.
- One hole remains, on two channels. Neither the per-forest weight nor the
  mask is part of the state, so a pipeline that discards the R5 holder and
  installs a DONOR's state into a fresh engine starts with neither, whatever
  the donor had, and the two stored states compare equal while the fits
  diverge. This is a
  contract item, decided in [The multiplier snap and the per-forest weight (2026-08-10)](bcf.md#the-multiplier-snap-and-the-per-forest-weight-2026-08-10) and pinned for the same-holder
  round trip in `inst/tinytest/test-forest-weights.R` and, for the mask, in
  `inst/tinytest/test-binary-weight-mask.R`. The mask channel's own reference -
  its contract, per-family composition and surfaces - is
  [The contract](active-rows-mask.md#the-contract).
- A flat C consumer owns every one of them, having no R5 layer to mirror
  through.

## 4. What this document does not commit

Per-forest decomposition of TEST fits: `testFitsAreDefined()` is false under
the BCF coupling, so there is nothing to decompose. Mid-sweep hooks: inside
the tree loop `totalFits` is stale until rebuilt after it
([`Chain::run`](../../src/bartcore/chain.hpp)), so a host reading a fit there would read a
partially updated one; the refusal is on invariant grounds before it is on
threading grounds. Per-forest saved-tree replay. Cross-host bitwise
reproducibility - within-host across any SIMD dispatch only.

## 5. The sweep-boundary hooks that exist

Two ship, `dbarts_sampler_setSweepHook` and `bartcore_runWithCallback`, and
neither is a mid-sweep hook; `dbarts_sampler_setCallback`, the flat API's
first, is retired.

`dbarts_sampler_setSweepHook` ([`dbarts_sampler_setSweepHook`](../../inst/include/dbarts/dbarts.h))
registers a compiled `dbarts_sweep_hook` that fires before every sweep of
every chain of a `dbarts_sampler_run`, on the thread that owns the chain,
with that chain's `dbarts_chain_view`. Its three operations set the chain's
own offset, the response transform held, set its sigma, and draw the level
the forest shares with a Gaussian level the larger sampler holds
(`drawSharedLevelShift`: the occupied leaves and the fits rise by the drawn
S, the chain's offset falls by it, and the larger sampler lowers its own
level by S; [level-shift-capi.md](level-shift-capi.md) proves it exact). They
are the only mutations legal inside a run: they reach that chain alone,
allocate nothing and call no R API, and a refused value answers a status
rather than an error. The chains' own offsets are the larger sampler's state, written again
before each sweep; a copy, a stored state and `sampler$data` carry the
sampler-wide offset, which a sampler-wide `setOffset` or a clear of the hook
reinstalls in every chain. While chains hold their own, a re-derivation of
the transform (`updateScale = TRUE` on the response, the weights or the
mask) is refused. A nonzero return stops the run as a draw callback's does,
and like a draw callback the hook lets no C++ exception escape. Every
`dbarts_sampler_*` entry called on the sampler during its run is refused: one
with a capability status answers `DBARTS_INVALID_ARGUMENT`, and any other does
nothing and makes the run raise an R error once its chains have joined.

`dbarts_sampler_setCallback` (retired: [`dbarts_sampler_setCallback`](../../inst/include/dbarts/dbarts.h)) takes
`(userData, sampler, chainIndex, sweepIndex, isBurnIn)` and returns 0 to stop
the run early. It fires at the top of each iteration, unthrottled by thinning,
before sigma enters the sweep. It is refused when `numThreads > 1 &&
numChains > 1`, at registration and again at run: a callback requires chains
to run inline, and inline multi-chain runs them sequentially, so the hook sees
chain c finish before chain c+1 starts.

`bartcore_runWithCallback` ([`bartcore_runWithCallback`](../../src/R_interface_bartcore.cpp)) was the
internal single-chain R hook that an earlier rbart_vi engine path used; the
port of rbart_vi that runs in 1.0-0 drives the plain sampler from R and does
not use it, and no function in dbarts calls it: it is kept as the entry host
packages build on when they move work into per-sweep callbacks. It refuses
more than one chain outright, hands the closure one argument - the 0-based
sweep index - and carries no `GetRNGstate`/`PutRNGstate` bracket by design:
the chain's generator never touches R's stream while the closure draws from
it, so R owns `.Random.seed` throughout. Every R call a sweep makes runs
under `R_ToplevelExec`, so an error becomes a cooperative stop re-raised in R
rather than a longjmp through C++ frames.

The caller's result buffers are written at strides fixed when the run
starts, so the entry refuses one not of its channel's type and length, and a
`setData` or test-predictor call inside the closure that changes the number
of observations or test observations stops the run with an error; one that
keeps both is legal, as between sweeps. A mutator called in the closure
under `updateState = TRUE` stores the state mid-run, with the run's starting
cursor over a saved-tree store that already holds some of its draws, so a
reload of that state serves them as earlier draws; a sampler driven through
this entry is built with `updateState = FALSE` and stores its state after
the run.

## 6. Graduation debt on the flat surface

A prototype written against R5 and then ported to a `LinkingTo: dbarts`
consumer meets four capabilities the flat surface does not carry: no
predictor mutation at all - no whole or column replacement, no
per-observation update, no joint session across samplers; no `setCutPoints`
and no `setData`; no
`predictVariance`; and no forest-indexed `predict` - `dbarts_sampler_predict`
takes no forest index, and per-forest fits are IN-SAMPLE only, through
`dbarts_sampler_getForestFits`. All four are recorded doors elsewhere; naming
them together here is what makes them on-ramp debt rather than trivia.

## Measured (2026-08-19, arm64 macOS, one host)

Bitwise identity, section 1. A 30-tree two-chain gaussian sampler at n = 200:
10 calls to `run(0L, 1L)` reproduce `run(0L, 10L)` with `identical()` on both
the location and the sigma channel. The same at
`forests = list(forest(), forest(basis = ~ factor(z)))`, on the location,
per-forest fit and amplitude channels. Negative half: a loop at `n.thin = 3`
reproduces a batched run at `n.thin = 3` and differs from one at `n.thin = 1`,
so the pin discriminates. The suite carries the multi-forest half at
["expect_identical(looped.train, batched$train)"](../../inst/tinytest/test-bcf-mutation-pins.R) and
["expect_identical(loopFits, batched$forestFits)"](../../inst/tinytest/test-bcf-reporting.R).

Cost of the loop, section 1. Twenty alternating rounds of 500 sweeps, 200
trees, n = 500, p = 5, per-round minimum: batched 0.150-0.152 s, looped
0.165-0.170 s, so the loop costs 1.09-1.13x a batched run of the same length,
equivalently runs at about 0.9x its throughput. Same machine, ratios of
alternated arms; the host was loaded, which the alternation and the
per-round minimum are there to reject.

Cost of an R composition, section 1. K single-forest samplers driven a sweep
at a time against ONE batched engine sampler at matched total trees (200),
same data, same alternation: 1.9-2.1x at K = 2, 2.8x at K = 4, 4.6-5.2x at
K = 8. The tax grows roughly linearly in K, because each sampler carries its
own per-sweep fixed cost - a response install, a weight install, a result
allocation - over the full n. Quoting it without that denominator is what
makes a composition price meaningless.

The refusal matrix, section 2, driven entry by entry through R5 on a
two-forest sampler: `setResponse`/`setOffset` allowed at
`updateScale = FALSE` and refused at TRUE; `setWeights`, `setSigma`,
`setForestWeights`, `setForestBasis`, `getForestAmplitudes` allowed;
`setData`, `setModel`, `setLeafPrior`, `setTestPredictor`, `predict`
refused; `setPredictor` allowed whole-matrix, column-granular and
per-observation. A single-forest control arm takes `updateScale = TRUE`,
`setData` and `setTestPredictor`.

The rebuild divergence, section 3. A 10-tree treatment forest at n = 200
carrying an excluding per-forest weight, run 20 sweeps, state stored; the
donor continued 5 sweeps against a FRESH engine given that state and run 5
sweeps. The two stored states are `identical()`; the treatment forest's fits
differ by 0.057 against a fit range of 0.035, so the divergence exceeds the
quantity itself.

Semantic continuity, the claim the Gibbs-sampler vignette's multiplier section
states to users. A two-forest
sampler with both amplitudes pinned - glue exactly (a, b0, b1) = (1, 0, 1),
so the model is `y = mu + z tau` - against the same model composed from two
single-forest samplers in R, n = 400, p = 4, sigma fixed, 8 chains of 500
burn-in and 1000 draws each, tree counts and tree prior stated identically on
both routes. With the remedies (y centered at its midrange, k fixed and each
forest's leaf prior set from the engine's own calibration) the posterior mean
CATE agrees to 0.022 rms and 0.067 pointwise on a CATE of 1.96 - 3.4%
pointwise, against a chain-to-chain Monte Carlo standard error of 0.015, so
the rms agreement is inside Monte Carlo error. Without them the difference is
0.053 rms and 0.233 pointwise, 11.9% of the CATE and several times the Monte
Carlo error: observable, which is what makes the documented price honest
rather than reassuring. Both routes recover the truth about equally well
(RMSE against the true CATE 0.226 engine, 0.222 remedied, 0.229 bare), which
is the point - these are two priors that agree closely, not a right one and a
wrong one.

## Status

LANDED, 2026-08-19.
