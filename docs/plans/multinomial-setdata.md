# multinomial-setdata: a multinomial sampler takes $setData, the number of rows free

Status: LANDED 2026-12-12 (see [Landing note](#landing-note)); planned 2026-12-11 on main fc959b74a, revised the
same day after its blind critique. MC1 was ruled (c) by the maintainer on 2026-12-11 (dec-B913), and the build
does (c). The sizing ([Size](#size)) is the orchestrator's call, recorded: package code is about 280
lines against the ruling's 260, the excess is in the tests, so it is not brought back under dec-B640. This plan
replaces the scratch draft of 2026-12-08 (dec-A504), which was written on the B5 branch before B5, the
count-column fix and threaded-chains landed. Every premise below was checked again on main.

agent: one opus implementer; one opus reviewer who runs the mutants under [Verification](#verification).
rng: NEUTRAL. A sampler that never calls $setData or $setWeights on a multinomial sampler draws bit for bit as
before, the one-forest replacement included. Both calls are refused today, so their draws are new.
window: its own engine slice, merged alone (engine features merge serially).
budget: about 140 engine, 100 bridge, 40 R, 30 help, 400 test lines, about 710 in all ([Size](#size));
`--preclean` on every install (`DataReplacement` in src/bartcore/data.hpp changes layout, and a
`ForestCombiner` virtual is added).

## Goal

A multinomial sampler takes `sampler$setData(newData)` and the number of rows may change. The new data object's
n x K count matrix is the response and its row sums are the trials. Its `offset.category` and
`offset.category.test` are the category offsets, and its weights are whole counts. Each category forest is
treated as a one-forest sampler's is: live splits are moved onto the new grid, trees are re-routed and emptied
subtrees collapse. Saved draws keep their splits, stored by value, and stay the functions they were. The softmax
combiner's per-row state is resized and pointed at the new buffers. The same sampler also takes `$setWeights`
(dec-A504 call 4). The BCF sampler keeps refusing $setData (dec-B640).

## What a user gets

```r
s <- dbarts(x, f, family = "multinomial")                # f a 3-level factor
s$run()
s$setData(dbartsData(x2, counts = Y2))                   # Y2: n2 x 3 counts, n2 free
s$run()                                                  # n2 x 3 x n.samples
s$setData(s$data)                                        # keeps everything, as on every family
s$setWeights(w)                                          # whole counts
```

- Taken, where it was refused (run on scratch/libs/tmut, main, shipped mode; probe1.R): "$setData is not
  available on a multinomial sampler: its K category forests fix their data at creation, ...". `$setWeights`
  was refused the same way ("an integer case weight is already row-wise replication ...").
- The trees are kept and fitted to the old counts, as `$setResponse` leaves them (dec-B628). The next sweep
  draws every latent against the new counts. `predict` on the saved draws returns what it returned before, a
  changed grid included.
- The categories are matched by name. A count matrix that names its columns is reordered to the sampler's
  categories, a name the sampler lacks is refused by name, and an unnamed matrix is read by position
  ([`matchCountColumns`](../../R/bartcore.R), the rule `$setResponse` follows on main). The same column
  permutation is applied to both category offsets, which `dbartsData()` lines up with the counts' own column
  order.
- The record of how the response was written, `counts.as.factor`, is taken from the new object's own slot.
  `setData(s$data)` on a sampler built from a factor keeps TRUE. A `dbartsData(counts = )` object gives FALSE, so
  the prior predictive and `predict(type = "ppd")` then return counts (the C24 check, below).
- If the new data leave out weights or a category offset, those are cleared (dec-A504 call 3), because the data
  object is the whole data, as a one-forest `$setData` clears a flat offset. A cleared category test offset
  leaves `$setTestPredictor` open, as on a sampler created without one.
- Zero-trial rows in the new data warn once, as at creation ([`warnZeroTrials`](../../R/data.R), already called
  by `$setData`).
- 0.9-34 had no multinomial family. Run on scratch/libs/cran (probe-cran.R): `dbarts()` takes no `family`, and the
  namespace holds no multinomial or count symbol. A gaussian `$setData` from 40 to 30 rows ran then, as it runs now.

Refused, each before anything moves:

| change | result | why |
|---|---|---|
| K differs, a named matrix with a category absent included | "$setData: 'counts' must have K categories", worded as `$setResponse` words it | K is the number of forests; a different K is a different sampler |
| row count differs | taken | dec-B640, as binomial (dec-B628) |
| category names differ | refused by name ([`matchCountColumns`](../../R/bartcore.R)) | same rule as `$setResponse` |
| predictor factor levels | as every family: read by label against the creation table ([`alignDataFactorLevels`](../../R/bartcore.R)) | the model does not differ here |
| no counts (bare numbers) | "$setData: a multinomial sampler's data carry its response as the n x K count matrix, which 'newData' does not; build it with dbartsData(x, counts = )" | dec-B573, dec-B536; worded as the binomial `$setData` refusal |
| a factor data object, `dbartsData(x2, f2)` | taken: one trial per row, labels matched by name to the sampler's categories in any order, a label the sampler lacks refused by name, the response recorded as a factor; a sampler that records no category names refuses it | MC1 (c), dec-B913 |
| flat offset or flat test offset | creation's words | a common shift is the softmax's null direction |
| weights not whole counts, or weights times trials over the cap | creation's words, with "$setData" as the caller | the Polya-Gamma draw count |
| sparse predictors | the existing refusal | unchanged |
| BCF | unchanged ([`refuseAmplitudeMutation`](../../R/bartcore.R)) | dec-B640 |

## Context

- Rulings: dec-B640 (this item, option b: "Use (b)"); dec-B628 and
  [frequency-weights.md](frequency-weights.md), call 62 (the binomial $setData this one follows); dec-B573 and
  dec-B536 (the response is one cbind); dec-B656 (a factor in `$setResponse`); dec-B661 (a mask takes
  `updateScale = TRUE` and derives nothing). The kept agent calls of the earlier draft are dec-A504, calls 1 to 4.
  BCF stays refused (board item multiforest-mutation-gaps).
- Engine: [`Sampler::setData`](../../src/bartcore/sampler.hpp), [`Chain::recoverTreeParameters`](../../src/bartcore/chain.hpp),
  [`Chain::applyNewData`](../../src/bartcore/chain.hpp), [`Chain::replaceData`](../../src/bartcore/chain.hpp),
  [`Chain::drawMissingDirections`](../../src/bartcore/chain.hpp),
  [`DataReplacement`](../../src/bartcore/data.hpp), [`MultinomialForestCombiner`](../../src/bartcore/combiner.hpp),
  [`ForestCombiner`](../../src/bartcore/combiner.hpp), [`MultinomialResponse`](../../src/bartcore/model.hpp),
  [`FlatNode`](../../src/bartcore/tree.hpp).
- Bridge: [`bartcore_setData`](../../src/R_interface_bartcore.cpp), [`bartcore_setWeights`](../../src/R_interface_bartcore.cpp),
  [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp), [`refuseStaleCategoryTestOffset`](../../src/R_interface_bartcore.cpp),
  [`refuseMultiForestMutation`](../../src/R_interface_bartcore.cpp), [`refuseMultiForestResponseMutation`](../../src/R_interface_bartcore.cpp),
  [`createMultinomialCountsHolder`](../../src/R_interface_bartcore.cpp), [`bartcore_setCounts`](../../src/R_interface_bartcore.cpp),
  [`sumMultinomialTrials`](../../src/R_interface_bartcore.cpp), [`enforceMultinomialWeightPolicy`](../../src/R_interface_bartcore.cpp),
  [`parseCategoryOffset`](../../src/R_interface_bartcore.cpp), [`parseCategoryTestOffset`](../../src/R_interface_bartcore.cpp),
  [`dropsUnitWeights`](../../src/R_interface_bartcore.cpp).
- R: [`bartcoreSamplerSetData`](../../R/bartcore.R), [`refuseCountsMutation`](../../R/bartcore.R),
  [`bartcoreSamplerSetCounts`](../../R/bartcore.R), [`matchCountColumns`](../../R/bartcore.R),
  [`validateMultinomialCounts`](../../R/data.R), [`alignCategoryColumns`](../../R/bart.R); `$setData` and
  `$setWeights` in R/dbarts.R.
- C API: none. inst/include/dbarts/dbarts.h has no setData or setWeights entry and no multinomial creation
  (board item multinomial-doors).

### The C24 check

The close-out of 2026-12-08 asked (C24) whether the doors that dec-B640 and dec-B656 build exist. BC5 (dec-A272)
depends on them, since they keep the record of how the response was written (`counts.as.factor`) in step with
the response. Run on scratch/libs/tmut (main, shipped mode, built 2026-12-11; probe1.R and probe3.R):

- dec-B656's door exists. `$setResponse(factor)` on a sampler built from a factor is taken and the counts match
  the labels. On a sampler built from a one-trial count matrix it flips `counts.as.factor` from FALSE to TRUE, and
  `samplePriorPredictive(type = "ppd")` then returns categories (2 x 40) instead of counts. A factor given to a
  sampler with three-trial rows is refused, naming the count matrix (dec-A308).
- dec-B640's door does not exist; this item builds it. BC5's gap is otherwise closed on main:
  `predict(type = "ppd")` returns categories for a fit built from a factor (4 x 3) and counts for one built from
  counts (4 x 3 x 3), and so does `samplePriorPredictive` (2 x 40 against 2 x 40 x 3). What this item owes BC5 is
  that `$setData` writes the record from the new object (agent call A9).

### What the reading found on main

1. The one-forest assertions in `Chain::recoverTreeParameters` and `Chain::applyNewData` exist because BCF copies
   per-forest amplitude bases at the creation n. The softmax coupling has none. Most of the code already walks
   every forest: `settleAfterAllocationFailure`, `resetEveryTree`, `drawMissingDirections`, `restateSavedDraws`,
   `resizeTestStorage` and `translateNamedSds`. Only three places handle forest 0 alone: the recover phase, the
   sizing in `applyNewData`, and the leaf block and tree loop in `replaceData`.
2. Saved trees are `FlatNode`s holding each split's cut value. `Chain::replaceData` remaps live trees only
   (`mapOldCutPointsOntoNew`), and `restateSavedDraws` changes leaf units only, a no-op here since
   `MultinomialResponse` has scale 1 and shift 0. So a correct build leaves every saved split value as it was.
3. `MultinomialResponse::setData` already resizes its working vector to the new n. The chain's other per-row
   buffers are either lazy (`composeForestWeights`) or belong to BCF alone (the orbit, the variance forest).
4. The combiner sizes these at creation: `raw_` (only under an offset), `omega_` (seeded at 1/4), `margins_`,
   `suffix_`, `prefix_`, `combined_`, `forestResponse_`, `forestWeights_`, `activeRows_` and `effectiveRows_`. It
   borrows `counts_`, `trials_`, `offset_`, `weights_` and `testOffset_`, each through an existing setter
   (`setCounts`, `setCategoryOffset`, which sizes `raw_`, `setCategoryTestOffset`, `setWeights`), and
   `setActiveRows(nullptr)` clears the mask. `composeEffectiveRows` reads `trials_` and `weights_`, so the order
   the setters run in matters once n changes. `rawTest_` and `combinedTest_` are sized when first used. `lastF_`
   needs no reset, because every sweep starts at f == 0, which always rebuilds the suffix.
5. A multinomial sampler reports `ResponseFamily::logistic`, so four branches of `bartcore_setData` would misread
   it: the refusal of counts given to a binary sampler, the binary weight policy, `validateResponseSupport` (the
   trials are not 0/1), and the closing `sampler.setWeights`. It needs its own branch, keyed on
   `shape.supportsCountsMutation` and placed ahead of all four.
6. Creation's count parse checks only the rows, because creation takes K from the matrix itself. At the swap K is
   the sampler's, so a narrower matrix would read past its end in `counts.assign(src, src + n * K)` if R were
   bypassed (a raw `.Call`, which test-binomial-bridge.R and test-data-handle.R already make). `bartcore_setCounts`
   holds a third copy of the same integer, row and K check and its own `sumMultinomialTrials` call.
7. `Sampler::setData` on main sets `sharedOffset_ = offset` (threaded-chains). A multinomial chain carries no flat
   offset, so the value is null here. Chains are swapped one after another, so threads add nothing.
8. `bartcore_setWeights` drops all-ones weights only where `dropsUnitWeights(shape.family)` says so. That reads
   `logistic` for a multinomial sampler, so an all-ones vector would be installed, although creation drops one
   ([`createMultinomialCountsHolder`](../../src/R_interface_bartcore.cpp) calls `dropUnitWeights`) and the comment on
   `dropsUnitWeights` lists multinomial. The draws are the same (w = 1 multiplies exactly), but the paths should
   read one predicate.
9. `dbartsData()` lines a category offset up with the counts' OWN column order
   ([`alignCategoryColumns`](../../R/bart.R): an unnamed offset, or one named as the counts, is returned as is).
   `matchCountColumns` then permutes the counts alone, so without a shared permutation a swap of counts named
   (w, u, v) onto a sampler of (u, v, w) would give category u the offset meant for w (the critique's p3.R; the
   alignment read here).
10. The emptiness of `ownedCategoryOffset` and `ownedCategoryTestOffset` is the has-offset flag:
    `refuseStaleCategoryTestOffset(!holder.ownedCategoryTestOffset.empty(), ...)` in `bartcore_setTestPredictor`
    and the C API read it so, and creation leaves both empty when absent. The copy-on-set rule of
    `bartcore_setData`, which sizes every buffer to the new n, must not reach them.
11. The binary sibling: a probit sampler built from a two-level factor takes `dbartsData(x2, g2)` at `$setData`, and
    `dbarts(dbartsData(x, g), family = "probit")` builds (probe6.R). The multinomial creation door refuses
    `dbartsData(x, f)` with a message that contradicts itself ("family \"multinomial\" cannot fit a 3-level factor
    response; a 3+-level factor is multinomial", from [`resolveClassificationFamily`](../../R/data.R)). This is
    new evidence for MC1.
12. Records that say these calls are refused: test-multinomial-r5-surface.R (`"fix their data at creation"`,
    `"row-wise replication"`); test-multi-forest-seam.R, whose comment also says weights are refused at
    multinomial creation, which is stale since frequency weights; composition-matrix.R (`"setData multinom"`,
    `"multinom|setWeights"`); the multinomial paragraph of man/dbartsSampler-class.Rd; docs/design/feature-matrix.md
    (the whole-data `setData` row); docs/design/multinomial.md (the mutation paragraph);
    docs/design/bart-as-a-component.md (the mutation table); the multi-forest op mask comment in
    tests/cpp/test_fuzz.cpp.

## The change by symbol

Engine (src/bartcore):

- `DataReplacement` gains `const CategoryCounts* categoryCounts = nullptr`. The new struct `CategoryCounts`
  borrows the n x K counts (int), the trials (int), the n x K category offset and the nTest x K category test
  offset (both may be null). The weights keep riding the `weights` argument. The struct's comment says which
  family reads which trials: a binomial response the double `trials`, a multinomial coupling the int
  `categoryCounts->trials`. One replacement path (A1).
- `ForestCombiner::resizeRows()` is the one new virtual, inert in the base and reached only where
  `supportsCountsMutation` holds (A2). In `MultinomialForestCombiner` it sizes the per-row scratch to
  `data_.numObservations` (`omega_` set to 1/4 on every row, A4; `margins_`, `suffix_`, `prefix_`, `combined_`,
  `forestResponse_`, `forestWeights_`), clears `activeRows_` and `effectiveRows_`, and nulls `weights_`,
  `offset_` and `testOffset_`, which may now describe other rows. It composes nothing. The chain then calls the
  existing setters in this order: `setCounts(counts, trials)` (composes with no weights, reading only the new
  trials), `setWeights(weights)`, `setCategoryOffset(offset)` (sizes `raw_`), `setCategoryTestOffset(testOffset)`.
  The host installs the new rows' mask afterward, as on every family. The re-point logic exists once. The
  comments that state n is fixed (`supportsCountsMutation`, `setCounts`, `setActiveRows`, `setCategoryOffset`,
  the class comment) now say n is fixed between $setData calls.
- `Chain::recoverTreeParameters` fills one parameter set per forest. `Chain::applyNewData` computes one chain-wide
  `numObservationsChanged` from `forests_[0].totalFits.size() != n` (equal to today's test wherever a forest holds a
  tree, and right for one of 0 trees) and sizes each forest's `indexBuffer`, `leafOf` or `treeFits`, `totalFits`
  and `treeY` under it. `Chain::replaceData` keeps the one-forest order: the response's `setData` and
  `translateNamedSds` once, then the combiner's `resizeRows` and setters, then the totals zeroed and the leaf block
  run for each forest, then `drawMissingDirections` once over all forests, then the tree loop for each forest
  (`markRebuildAt(f, t)`), then `resizeTestStorage`, the variance block and `restateSavedDraws` as now. At one
  forest this is the same sequence of operations as today. The asserts state the real condition, no amplitude
  bases: `combiner_ == nullptr || combiner_->totalAmplitudes() == 0`. The catch in `applyNewData` regathers each
  forest's covariates.
- `Sampler::setData` keeps per-chain, per-forest parameters. It returns false with the sampler untouched for a
  sampler whose combiner carries amplitudes, and for counts given to a sampler without them or missing on one that
  has them, as the binomial trials guard does (A2).

Bridge (src/R_interface_bartcore.cpp):

- One count-parse helper serves all three doors: creation (`createMultinomialCountsHolder`, which passes the
  matrix's own K), `bartcore_setCounts` and `bartcore_setData` (both pass `shape.numReportedLocations`). It checks
  the integer type, the rows and K, and sums the trials through `sumMultinomialTrials` (A5).
- `bartcore_setData` calls `refuseMultiForestMutation` only where `!shape.supportsCountsMutation` (A6). The
  multinomial branch comes first. It reads the `counts`, `offset.category` and `offset.category.test` slots,
  refuses a flat offset or test offset, applies `enforceMultinomialWeightPolicy` and the weights-times-trials cap,
  drops all-ones weights, skips the four logistic arms and the closing `setWeights`, and passes a null y (A9).
  After the engine takes them, it moves the buffers it owned during the call into `ownedCounts`, `ownedTrials`,
  `ownedWeights`, `ownedCategoryOffset` and `ownedCategoryTestOffset`, which keeps the pointers the engine was
  handed. `ownedWeights` follows copy-on-set (sized to the new n). Both category buffers stay EMPTY where the new
  data carry no such offset (finding 10).
- `dropsUnitWeights` takes the shape and answers true for a counts sampler, as its comment says. Creation, the
  `$setData` branch and `bartcore_setWeights` read this one predicate (finding 8).
  `refuseMultiForestResponseMutation` lets the weights conduit on a counts sampler take `updateScale = TRUE` and
  derive nothing, as the mask conduit already does (A8).

R:

- `$setData` drops its `refuseCountsMutation` call. On a multinomial sampler, `bartcoreSamplerSetData` refuses data
  without counts in its own words, adding the factor clause where `newData` carries a factor (the table above);
  checks K; runs `validateMultinomialCounts`; computes the column permutation once, beside `matchCountColumns`
  (or returned by it), and applies it to `counts`, `offset.category` and `offset.category.test` together (finding
  9); writes `y` as the row sums; and keeps the new object's `counts.as.factor`. All of this lands in `newData`
  before `sampler$dataHeld <- newData`, so a re-creation after a reload finds it.
- `$setWeights` drops its `refuseCountsMutation` call. Its weights are checked as creation checks them and mirrored
  into `data@weights`.
- Help: the `$setData` and `$setWeights` docstrings, and the multinomial paragraph of man/dbartsSampler-class.Rd
  (which lists $setData and $setWeights among the refused). NEWS: none. Multinomial is new in 1.0-0, and NEWS lists
  no count sampler's mutators.

## Constraints

- RNG class neutral. Frozen: every existing draw; the order of operations in the one-forest replacement;
  dbarts.h; the state format (counts are data and ride no state block).
- Saved splits are never remapped: they are stored by value, and moving them would change what saved draws
  predict.
- `drawMissingDirections` runs once per chain per swap, over every forest and saved draw, never once per forest.
- Out of scope: BCF $setData; a donor warm start with several forests; the formula interface and the C API
  creation path (multinomial-doors); masking per forest (refused on model grounds). A factor data object is in
  scope under MC1 (c), dec-B913: a factor naming fewer than K labels is taken (the counts get a zero column),
  unlike a named count matrix missing a category, which the K check refuses.

## Steps

1. Engine: `CategoryCounts` and the `DataReplacement` field; `resizeRows` and the setter sequence; the per-forest
   recover, sizing and replace; the `Sampler::setData` guards; restated comments. tests/cpp cases E1 to E10.
2. Bridge: the shared count parse at all three doors; the multinomial branch of `bartcore_setData`; the narrowed
   refusal; `dropsUnitWeights` on the shape; the `updateScale` arm.
3. R and help: `$setData`, `bartcoreSamplerSetData` (the shared permutation), `$setWeights`, the docstrings and the
   Rd paragraph; test-multinomial-setdata.R (new), added to .github/valgrind-targeted.txt; the pins in finding 12
   rewritten.
4. Records: the design docs in finding 12; the board item; a ledger entry for the agent calls A1 to A11 and MC1's
   answer.

## Verification

tests/cpp (test_sampler.cpp, test_alloc.cpp, test_fuzz.cpp):

- E1, exact, rows changed: sampler A on D1 runs, then takes `setData(D2)` with a derived grid. Sampler B is created
  on D2 with A's new grid (its `n.cuts` and quantile rule too) and A's missing-value flags (`options.missingSeen`),
  and installs A's state (trees and generator) at the switch. Both run, and their draws, saved trees and test fits
  must be bitwise equal. D1 holds a missing value in a column D2 does not, so the flags matter. The builder first
  checks the premise that a state install routes rows into the same order as `resetObservations` plus
  `repartitionSubtree`, and that both sum totals from the leaves in tree order. If the premise fails, the builder
  reports it; no tolerance is substituted.
- E2, exact, same data back: A takes its own x and counts back at a fixed n. Twin B has its totals summed again
  from the leaves. Both run bitwise equal.
- E3: with a derived grid that moves splits, every forest's live splits are checked against the new cuts nearest
  in value, and every saved split is checked bitwise unchanged.
- E4: new rows that empty a node in a forest other than 0; that forest collapses, and its tree has the expected
  number of leaves.
- E5, stale pointers: after the swap, the old counts, trials, weights and offsets are overwritten with -1 and NaN
  before the next sweep, so a combiner that still reads them fails.
- E6: a zero-trial row and a weight-0 row past the old n; no NaN in any working response or fit.
- E7: a mask installed before a swap at fixed n is cleared after it.
- E8: n grows and then shrinks, with an offset, a test offset and weights. The width of `combinedTestFits`, the
  effective rows and the replay of saved draws must match a fresh sampler on the new data. A BCF sampler's
  `setData` returns false and leaves it untouched, and so do the A2 cases.
- E9, missing directions and the generator: a swap that first gives a column a missing value draws its rules'
  directions on all K forests, live and saved; the generator state after the swap equals that of a reference
  chain that ran one `drawMissingDirections` over all K forests, and the directions drawn match it.
- E10, saved draws across a changed grid: predictions from the saved draws at a fixed new x, before and after a
  `setData` with another n and a derived grid that moves splits, with no column first gaining a missing value, are
  bitwise identical.
- test_alloc's setData harness gains a multinomial arm at a changed n: an allocation failure inside the swap leaks
  nothing and leaves a sampler the host can destroy. No fixed-n settle is pinned (A3). test_fuzz's multinomial
  runs gain `OP_SET_DATA` with counts, and the multi-forest op mask comment is corrected.

tinytest (test-multinomial-setdata.R, new):

- The R-level twin of E1: A runs on D1 and takes `$setData(D2)` followed by `A$storeState()`, so `A$state` is the
  state after the swap whatever `control@updateState` says. B is created from A's new data object (its grid,
  `missing.seen` and count records included), with A's control and model, and takes `A$state`. `A$run()` and
  `B$run()` must be identical.
- Column order (B1): counts named in another order than the sampler's, with a category offset and a test offset
  that vary by row and are not symmetric in the categories. The swapped sampler must run identical to a twin
  given the same data with the columns already in the sampler's order.
- Saved draws (B2): `predict` from the saved draws at a fixed x, before and after a `$setData` with another n and
  a derived grid that moves splits, identical.
- Same data back: the trees and the saved-draw predictions are identical.
- New rows: the dimensions of `$run()`, `predict`, `data@counts` (named, reordered by name), `data@y`, and
  `counts.as.factor` (TRUE kept, FALSE from a count object). A save and load must re-create the sampler with the
  new counts and offsets. A raw `.Call` with a J < K matrix is refused at `$setData` and at `$setResponse` (A5).
- Test offset cleared (S3): a swap from data with a category test offset to data with `x.test` and none, then
  `$setTestPredictor(x3)` is taken.
- Each refusal in the table, each leaving the sampler as it was (state and data compared); a factor data object
  is taken at both doors (MC1 (c)), and creation's message no longer contains "cannot fit". The zero-trial warning fires once, counted with
  `withCallingHandlers`.
- `$setWeights`: whole counts are taken and mirrored, all ones run as none, non-whole or over-cap weights are
  refused, and `updateScale = TRUE` is taken.

Mutants the reviewer runs, each with the gate that catches it:

| mutant | caught by |
|---|---|
| loop only forest 0 in `replaceData` | E3, E4 |
| remap saved splits onto the new grid | E3, E10, the saved-draw tinytest |
| call `drawMissingDirections` inside the forest loop | E9 |
| skip the `omega_` resize | ASan on tests/cpp, n grown |
| resize `omega_` without the 1/4 seed | E6 |
| keep the old `effectiveRows_` or `activeRows_` | E7 |
| `setWeights` before `setCounts` in the setter sequence | ASan on tests/cpp, n grown |
| leave any borrowed pointer on the old buffer in the engine | E5 |
| reorder the counts only, not the category offsets | the column-order tinytest |
| size the category buffers under copy-on-set | the test-offset tinytest |
| drop the K check in the parse helper | the raw `.Call` tinytest |
| write `counts.as.factor` as TRUE always | the record tinytest |
| omit the `ownedCategoryOffset` move in `bartcore_setData` | sanitizers.yaml or valgrind.yaml (`run=full`) only |

The last mutant is invisible to every local gate: the freed closure buffer usually still holds the values. The
reviewer confirms one of the two CI workflows catches it, by one dispatched run on a throwaway mutant branch or a
local R-loaded ASan run as [Gate hygiene](README.md#gate-hygiene) describes.

Commands (`<lib>` the slice's own `--preclean` library, `buildInfo()$mode` checked first):

```sh
cd tests/cpp && make OPT="-O2 -g -fsanitize=address,undefined" && ASAN_OPTIONS=detect_container_overflow=0 ./test_bartcore
R_LIBS=<lib> Rscript -e 'library(dbarts); tinytest::run_test_file("inst/tinytest/test-multinomial-setdata.R")'
R_LIBS=<lib> Rscript -e 'tinytest::test_package("dbarts", lib.loc = "<lib>")'   # one process, default ncpu
R_LIBS=<lib> Rscript benchmarks/R/equivalence.R compare benchmarks/baselines/equivalence-a11a2451.rds --bitwise --strict-coverage
R_LIBS=<lib> Rscript benchmarks/R/bcf-equivalence.R compare benchmarks/baselines/bcf-equivalence-38da480c.rds --bitwise
R_LIBS=<lib> Rscript benchmarks/R/multinomial-equivalence.R compare benchmarks/baselines/multinomial-equivalence-80b1c8d4.rds --bitwise
R_LIBS=<lib> Rscript benchmarks/R/multinomial-exact.R quick
R_LIBS=<lib> Rscript benchmarks/R/composition-matrix.R
R_LIBS=<lib> Rscript benchmarks/R/mutation-battery.R verify-anchors
```

Expected: tests/cpp passes with no sanitizer report; the new file and the full suite pass; the three compares
report identical draws for all 55, all bcf and all 11 scenarios (counting the per-scenario lines, no "max |z|"
line); multinomial-exact.R passes as before (it does not call $setData; it checks that the chain refactor left the
sampler sound); composition-matrix.R green. Then the cheap chain: `lintr::lint_package()`, `air format --check .`,
tools/check-rc-codoc.R, tools/check-win-drift.R, tools/check-doc-freshness.R, each on its own exit status; the
arm64 snapshots unchanged. CI on the branch tip: every per-push workflow, cpp-leak, sanitizers.yaml,
equivalence.yaml, and valgrind.yaml with `run=full` (the bridge's owned buffers change hands). No baseline
re-record, no snapshot regeneration, no exact-posterior gate of the posterior-changing class, no bench compare (no
sweep code changes).

## Size

| layer | lines | the ruling's estimate |
|---|---|---|
| engine | about 140 (combiner 30 with comments, chain 70, sampler 25, data 15) | 200 |
| bridge | about 100 (the branch around four logistic arms, the shared parse at three doors, five buffer moves, the shape predicate, the weights conduit) | 40 |
| R | about 40 ($setData 25 with the permutation, $setWeights 5, removals) | 20 |
| package code | about 280 | about 260 |
| help | about 30 | (none stated) |
| tests | about 400 (tests/cpp 220, tinytest 180) | 150 |
| total | about 710 | about 410 |

The orchestrator's call, recorded: package code is about 280 lines against the ruling's 260, and the excess is in
the tests, so the sizing is not brought back under dec-B640. MC1 (b) or (c) would add about 15 to 25 R lines and
30 to 40 test lines.

## Calls for the maintainer

MC1 (ruled (c), the maintainer, 2026-12-11, dec-B913; the options below are as shown). A factor data object at `$setData`. dec-A504 call 1, kept at the 2026-12-08 close-out, refuses
`s$setData(dbartsData(x2, f2))`. Its reason was that creation's data-object door refuses `dbartsData(x, f)`, and
it moved the question to multinomial-doors (whose board body does not record it). A user who built the sampler
from a factor, `dbarts(x, f, family = "multinomial")`, would write new data that way. The binary sibling takes
it at both doors (finding 11), and `$setResponse` takes the factor itself (dec-B656). Options:

- (a) Refuse, as dec-A504 call 1 kept, in `$setData`'s own words naming the count matrix. No cost. The user builds
  the one-hot count matrix by hand.
- (b) `$setData` takes a factor data object: one trial per row, labels matched by name to the sampler's
  categories as `factorAsCounts` matches them, a label the sampler lacks refused by name, and the record set to
  factor. The trials-held restriction of dec-B656 does not apply, because here the rows are new. About 15 R and
  30 test lines.
- (c) Both data-object doors take a factor data object: `$setData` as in (b), and creation, so that
  `dbarts(dbartsData(x, f), family = "multinomial")` builds a sampler whose categories are the factor's levels and
  the self-contradicting message goes. About 25 R and 40 test lines. The two doors move together, which was the
  reason given for (a).

Recommendation: (c). Ruled (c), dec-B913.

## Agent calls (the reviewer checks them)

- A1, engine interface: `DataReplacement` carries the counts, and there is one replacement path. Alternative: a
  second `Sampler::setData`, which would duplicate its checks and phases.
- A2, combiner: one new virtual, `resizeRows`, then the existing setters, reached under the existing
  `supportsCountsMutation`, and no new predicate. Alternatives: a `replaceRows` that restates the five setters
  (the draft's), or a `supportsDataReplacement` predicate, which would give one capability two names. The bridge
  refuses each of the engine's false returns first, so the `!installed` arm's level-code wording cannot be reached
  from R. A tests/cpp case pins the false returns.
- A3, exception guarantee: at a changed n the chain is not settled (documented). At a fixed n the combiner can still
  allocate (`raw_` in `setCategoryOffset`, `effectiveRows_` where the new data first bring a zero-trial row or a
  weight of 0), so no settle is promised there either. No host relies on one: `bartcore_setData` releases the
  sampler on any `std::exception` and R re-creates it from its stored state, as with one forest. Alternative: build
  everything locally and swap, which buys nothing a host reads.
- A4: `omega_` is set to 1/4 on every row, which is creation's state. A row whose precision is 0 keeps its omega,
  and `formForestResponse` divides by it, so a 0 there would give 0/0. Alternative: resize only, keeping old values
  for rows that survive. That is also valid, but the E1 twin is then equal only because the stale values are never
  read.
- A5, bridge: one count-parse helper at creation, `$setResponse` and `$setData` checks both dimensions, against the
  matrix's own K at creation and `shape.numReportedLocations` at the two swaps. Alternative: an R-side check only,
  which a raw `.Call` bypasses, or two helpers.
- A6: `refuseMultiForestMutation` is narrowed at the `$setData` call site only. `$setModel` and its other callers
  are unchanged. Alternative: a flag argument on the helper.
- A7: `updateScale` and `updateStandardization` at `$setData` are accepted and have nothing to act on (there is
  no range, and the leaf is constant), as a count sampler's `$setResponse` ignores `updateScale`
  (frequency-weights call 61). Alternative: refuse a TRUE, against dec-B661's reading for the mask.
- A8: `$setWeights` takes whole counts and treats all ones as none (dec-A504 call 4). `updateScale = TRUE` is taken
  and derives nothing. Alternative: keep the R refusal, which no ruling of the maintainer's stands behind (it was
  added with the multinomial surface on 2026-08-24, 5a3bc2766, when only all-ones weights were taken).
- A9, forced by correctness rather than a surface choice: `counts.as.factor` comes from the new object's slot, and
  the y handed to `Sampler::setData` is null on this route, since `MultinomialResponse::setData` ignores it. The
  alternative, always TRUE for a sampler created from a factor, would record categories for rows of several trials,
  which `predict(type = "ppd")` cannot honor.
- A10: omitted weights and category offsets are cleared (dec-A504 call 3). Alternative: keep the sampler's, which
  `setData(s$data)` does not need, since the setters mirror into those slots.
- A11: no new exact-posterior arm. E1's bitwise twin reduces a swapped sampler to a fresh one, which arms 1 to 8 of
  multinomial-exact.R already check. Alternative: an arm 9, arm 3's enumeration reached through a $setData from
  other rows, at about 40 lines and one more quadrature in the weekly run.

## Landing note

Landed 2026-12-12 on branch mn-setdata, rebased onto main b7bdfc5ac and fast-forwarded; the rebase had no conflicts. A multinomial sampler takes `$setData`
with the number of rows free and `$setWeights` with whole counts, and takes a factor data object at both doors (MC1
(c), dec-B913). Commits, in order: the plan (53e9c03f3) and its revision after the critique (ef69ca9a6); the engine
(25fbd5607), where [src/bartcore/combiner.hpp:1057](https://github.com/vdorie/dbarts/blob/25fbd56079d7b670823f88cf31308c80aaac46a0/src/bartcore/combiner.hpp#L1057)
declares `resizeRows`; the bridge (882a56a1b), where [src/R_interface_bartcore.cpp:7466](https://github.com/vdorie/dbarts/blob/882a56a1b32fb31d76269ac0da0c8d441dd135b9/src/R_interface_bartcore.cpp#L7466)
starts `bartcore_setData`; R (8159cbb99), where [R/bartcore.R:209](https://github.com/vdorie/dbarts/blob/8159cbb99082040e417d756d989bfaddb61a2188/R/bartcore.R#L209)
defines `takeDataCounts`; the pins that held both refused (5c2204c74); the first review's fixes F1 and N1 (78e5fd554)
and F2, N3 and N4 (a04ddda5d); MC1 (c) (657841b83), where [R/data.R:3129](https://github.com/vdorie/dbarts/blob/657841b83c127e9ddffcdeeb1a8fdc95674acbf5/R/data.R#L3129)
defines `dataLabelsAsCounts`; and the second review's fixes (92e428283). The calls made are recorded in dec-A541.

RNG class neutral: the equivalence trio is bitwise identical (55, 19 and 11) and the four snapshot files pass. Gates
on 657841b83 (the builder, audited by the second review): the full suite in one process 46739 results, 0 failed;
tests/cpp 594 ok plain and under ASan and UBSan; multinomial-exact quick; lint, air, codoc, win-drift,
doc-freshness and verify-anchors clean. On 92e428283, an R and tests round: the full suite 46741, 0 failed, and the
same lint and doc gates. Package code is 493 lines added against the 420 stop line, about 67 of them the scope dec-B913
added, so it was not brought back to the maintainer. Two reviews: the first LAND after fixes (F1 to F3, N1 to N5),
the second LAND after fixes (six, all made and checked). Not in scope here: `bart()` with a factor data object under
`family = "multinomial"` stays refused, its message naming the formula and matrix interfaces, which `bart()` takes.
CI: dispatched on the branch tip with valgrind run=full; result recorded at the fast-forward.
