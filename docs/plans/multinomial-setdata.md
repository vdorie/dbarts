# multinomial-setdata: a multinomial sampler takes $setData, the number of rows free

Status: PLANNED 2026-12-11 on main fc959b74a, not built. One call is open for the maintainer
([Calls for the maintainer](#calls-for-the-maintainer), MC1). The sizing is well above the ruling's estimate in
the bridge and the tests ([Size](#size)), so by dec-B640's own words it goes back to the maintainer. This plan
replaces the scratch draft of 2026-12-08 (dec-A504), which was written on the B5 branch before B5, the
count-column fix and threaded-chains landed. Every premise below was checked again on main.

agent: one opus implementer; one opus reviewer who runs the mutants under [Verification](#verification).
rng: NEUTRAL. A sampler that never calls $setData or $setWeights on a multinomial sampler draws bit for bit as
before, the one-forest replacement included. Both calls are refused today, so their draws are new.
window: its own engine slice, merged alone (engine features merge serially).
budget: about 160 engine, 90 bridge, 30 R, 30 help, 330 test lines, about 640 in all ([Size](#size));
`--preclean` on every install (`DataReplacement` in src/bartcore/data.hpp changes layout, and a
`ForestCombiner` virtual is added).

## Goal

A multinomial sampler takes `sampler$setData(newData)` and the number of rows may change. The new data object's
n x K count matrix is the response and its row sums are the trials. Its `offset.category` and
`offset.category.test` are the category offsets, and its weights are whole counts. Each category forest and its
saved draws are treated as a one-forest sampler's are: splits are moved onto the new grid, trees are re-routed,
emptied subtrees collapse, and saved draws stay the functions they were. The softmax combiner's per-row state
is resized and pointed at the new buffers. The same sampler also takes `$setWeights` (dec-A504 call 4). The BCF
sampler keeps refusing $setData (dec-B640).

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
  draws every latent against the new counts. `predict` on the saved draws returns what it returned before.
- The categories are matched by name. A count matrix that names its columns is reordered to the sampler's
  categories, a name the sampler lacks is refused by name, and an unnamed matrix is read by position. This is
  [`matchCountColumns`](../../R/bartcore.R), the rule `$setResponse` already follows on main.
- The record of how the response was written, `counts.as.factor`, is taken from the new object's own slot.
  `setData(s$data)` on a sampler built from a factor keeps TRUE. A `dbartsData(counts = )` object gives FALSE, so
  the prior predictive and `predict(type = "ppd")` then return counts (the C24 check, below).
- If the new data leave out weights or a category offset, those are cleared (dec-A504 call 3), because the data
  object is the whole data, as a one-forest `$setData` clears a flat offset.
- Zero-trial rows in the new data warn once, as at creation ([`warnZeroTrials`](../../R/data.R), already called
  by `$setData`).
- 0.9-34 had no multinomial family. Run on scratch/libs/cran (probe-cran.R): `dbarts()` takes no `family`, and the
  namespace holds no multinomial or count symbol. A gaussian `$setData` from 40 to 30 rows ran then, as it runs now.

Refused, each before anything moves:

| change | result | why |
|---|---|---|
| K differs | "$setData: 'counts' must have K categories", worded as `$setResponse` words it | K is the number of forests; a different K is a different sampler |
| row count differs | taken | dec-B640, as binomial (dec-B628) |
| category names differ | refused by name ([`matchCountColumns`](../../R/bartcore.R)) | same rule as `$setResponse` |
| predictor factor levels | as every family: read by label against the creation table ([`alignDataFactorLevels`](../../R/bartcore.R)) | the model does not differ here |
| no counts (bare numbers) | creation's words, with "$setData" as the caller | dec-B573, dec-B536 |
| a factor data object, `dbartsData(x2, f2)` | refused, as creation's data-object door refuses one (dec-A504 call 1) | open: MC1 |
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
  [`DataReplacement`](../../src/bartcore/data.hpp), [`MultinomialForestCombiner`](../../src/bartcore/combiner.hpp),
  [`ForestCombiner`](../../src/bartcore/combiner.hpp), [`MultinomialResponse`](../../src/bartcore/model.hpp).
- Bridge: [`bartcore_setData`](../../src/R_interface_bartcore.cpp), [`bartcore_setWeights`](../../src/R_interface_bartcore.cpp),
  [`refuseMultiForestMutation`](../../src/R_interface_bartcore.cpp), [`refuseMultiForestResponseMutation`](../../src/R_interface_bartcore.cpp),
  [`createMultinomialCountsHolder`](../../src/R_interface_bartcore.cpp), [`bartcore_setCounts`](../../src/R_interface_bartcore.cpp),
  [`sumMultinomialTrials`](../../src/R_interface_bartcore.cpp), [`enforceMultinomialWeightPolicy`](../../src/R_interface_bartcore.cpp),
  [`parseCategoryOffset`](../../src/R_interface_bartcore.cpp), [`parseCategoryTestOffset`](../../src/R_interface_bartcore.cpp),
  [`dropsUnitWeights`](../../src/R_interface_bartcore.cpp).
- R: [`bartcoreSamplerSetData`](../../R/bartcore.R), [`refuseCountsMutation`](../../R/bartcore.R),
  [`bartcoreSamplerSetCounts`](../../R/bartcore.R), [`matchCountColumns`](../../R/bartcore.R),
  [`validateMultinomialCounts`](../../R/data.R); `$setData` and `$setWeights` in R/dbarts.R.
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
   sizing in `applyNewData`, and the leaf block and tree loop in `replaceData`. Saved draws hold thresholds by
   value. `restateSavedDraws` moves nothing here, since `MultinomialResponse` has scale 1 and shift 0.
2. `MultinomialResponse::setData` already resizes its working vector to the new n. The chain's other per-row
   buffers are either lazy (`composeForestWeights`) or belong to BCF alone (the orbit, the variance forest).
3. The combiner sizes these at creation: `raw_` (only under an offset), `omega_` (seeded at 1/4), `margins_`,
   `suffix_`, `prefix_`, `combined_`, `forestResponse_`, `forestWeights_`, `activeRows_` and `effectiveRows_`. It
   borrows `counts_`, `trials_`, `offset_`, `weights_` and `testOffset_`. `rawTest_` and `combinedTest_` are sized
   when first used. `lastF_` needs no reset, because every sweep starts at f == 0, which always rebuilds the suffix.
4. A multinomial sampler reports `ResponseFamily::logistic`, so four branches of `bartcore_setData` would misread
   it: the refusal of counts given to a binary sampler, the binary weight policy, `validateResponseSupport` (the
   trials are not 0/1), and the closing `sampler.setWeights`. It needs its own branch, keyed on
   `shape.supportsCountsMutation` and placed ahead of all four.
5. Creation's count parse checks only the rows, because creation takes K from the matrix itself. At the swap K is
   the sampler's, so a narrower matrix would read past its end in `counts.assign(src, src + n * K)` if R were
   bypassed (a raw `.Call`, which the tests already make).
6. `Sampler::setData` on main sets `sharedOffset_ = offset` (threaded-chains). A multinomial chain carries no flat
   offset, so the value is null here.
7. `bartcore_setWeights` drops all-ones weights only where `dropsUnitWeights(shape.family)` says so. That reads
   `logistic` for a multinomial sampler, so an all-ones vector would be installed, although creation drops one
   ([`parseMultinomialData`](../../src/R_interface_bartcore.cpp) calls `dropUnitWeights`) and the comment on
   `dropsUnitWeights` lists multinomial. The draws are the same (w = 1 multiplies exactly), but the two paths
   should agree.
8. The binary sibling: a probit sampler built from a two-level factor takes `dbartsData(x2, g2)` at `$setData`, and
   `dbarts(dbartsData(x, g), family = "probit")` builds (probe6.R). The multinomial creation door refuses
   `dbartsData(x, f)` with a message that contradicts itself ("family \"multinomial\" cannot fit a 3-level factor
   response; a 3+-level factor is multinomial", from [`resolveClassificationFamily`](../../R/data.R)). This is
   new evidence for MC1.
9. Records that say these calls are refused: test-multinomial-r5-surface.R (`"fix their data at creation"`,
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
  offset (both may be null). The weights keep riding the `weights` argument. One replacement path (A1).
- `ForestCombiner::replaceRows(const CategoryCounts&, const double* weights)` is a new virtual, inert in the base
  and gated by the existing `supportsCountsMutation` (A2). In `MultinomialForestCombiner` it first allocates `raw_`
  where the new data carry an offset. Then it points the five borrowed pointers at the new buffers, sizes
  `omega_` (all set to 1/4, A4), `margins_`, `suffix_`, `prefix_`, `combined_`, `forestResponse_` and
  `forestWeights_`, clears `activeRows_` (the host installs the new rows' mask afterward), and composes
  `effectiveRows_`. The comments that state n is fixed (`supportsCountsMutation`, `setCounts`, `setActiveRows`,
  `setCategoryOffset`, the class comment) now say n is fixed between $setData calls.
- `Chain::recoverTreeParameters` fills one parameter set per forest. `Chain::applyNewData` sizes each forest's
  `indexBuffer`, `leafOf` or `treeFits`, `totalFits` and `treeY` by that forest's own changed test.
  `Chain::replaceData` keeps the one-forest order: the response's `setData` and `translateNamedSds` once, then
  `replaceRows`, then the totals zeroed and the leaf block run for each forest, then `drawMissingDirections` once,
  then the tree loop for each forest (`markRebuildAt(f, t)`), then `resizeTestStorage`, the variance block and
  `restateSavedDraws` as now. At one forest this is the same sequence of operations as today. The asserts become
  `forests_.size() == 1 || supportsCountsMutation()`, and the comments that say SINGLE FOREST ONLY state the
  real condition (the amplitude bases). The catch in `applyNewData` regathers each forest's covariates.
- `Sampler::setData` keeps per-chain, per-forest parameters. It returns false with the sampler untouched for a
  sampler of several forests without the counts capability, and for counts given to a sampler without them or
  missing on one that has them, as the binomial trials guard does (A2).

Bridge (src/R_interface_bartcore.cpp):

- `bartcore_setData` calls `refuseMultiForestMutation` only where `!shape.supportsCountsMutation` (A6). The
  multinomial branch comes first. It reads the `counts`, `offset.category` and `offset.category.test` slots
  through one shared parse helper (A5), refuses a flat offset or test offset, applies
  `enforceMultinomialWeightPolicy` and the weights-times-trials cap, drops all-ones weights, skips the four
  logistic arms and the closing `setWeights`, and passes a null y (A9). After the engine takes them, it moves the
  buffers it owned during the call into `ownedCounts`, `ownedTrials`, `ownedWeights`, `ownedCategoryOffset` and
  `ownedCategoryTestOffset`, which keeps the pointers the engine was handed, as the existing copy-on-set comment
  states.
- `createMultinomialCountsHolder` calls the same parse helper, checking the matrix against its own K.
- `bartcore_setWeights` treats all-ones weights as none on `shape.supportsCountsMutation` as well (finding 7).
  `refuseMultiForestResponseMutation` lets the weights conduit on a counts sampler take `updateScale = TRUE` and
  derive nothing, as the mask conduit already does (A8).

R:

- `$setData` drops its `refuseCountsMutation` call. On a multinomial sampler, `bartcoreSamplerSetData` refuses data
  without counts (creation's words, the caller named), checks K, runs `validateMultinomialCounts` and
  `matchCountColumns`, writes `y` as the row sums, and keeps the new object's `counts.as.factor`. All of this lands
  in `newData` before `sampler$dataHeld <- newData`, so a re-creation after a reload finds it.
- `$setWeights` drops its `refuseCountsMutation` call. Its weights are checked as creation checks them and mirrored
  into `data@weights`.
- Help: the `$setData` and `$setWeights` docstrings, and the multinomial paragraph of man/dbartsSampler-class.Rd
  (which lists $setData and $setWeights among the refused). NEWS: none. Multinomial is new in 1.0-0, and NEWS lists
  no count sampler's mutators.

## Constraints

- RNG class neutral. Frozen: every existing draw; the order of operations in the one-forest replacement;
  dbarts.h; the state format (counts are data and ride no state block).
- Out of scope: BCF $setData; a donor warm start with several forests; the formula interface and the C API
  creation path (multinomial-doors); masking per forest (refused on model grounds). A factor data object is in
  scope only if MC1 says so.

## Steps

1. Engine: `CategoryCounts` and the `DataReplacement` field; `replaceRows`; the per-forest recover, sizing and
   replace; the `Sampler::setData` guards; restated comments. tests/cpp cases E1 to E9 (below).
2. Bridge: the shared count parse; the multinomial branch of `bartcore_setData`; the narrowed refusal; the
   `bartcore_setWeights` all-ones rule and the `updateScale` arm.
3. R and help: `$setData`, `bartcoreSamplerSetData`, `$setWeights`, the docstrings and the Rd paragraph;
   test-multinomial-setdata.R (new); the pins in finding 9 rewritten.
4. Records: the design docs in finding 9; the board item; a ledger entry for the agent calls A1 to A11 and MC1's
   answer.

## Verification

tests/cpp (test_sampler.cpp, test_alloc.cpp, test_fuzz.cpp):

- E1, exact, rows changed: sampler A on D1 runs, then takes `setData(D2)` with a derived grid. Sampler B is created
  on D2 with A's new grid and installs A's state (trees and generator) at the switch. Both run, and their draws,
  saved trees and test fits must be bitwise equal. The builder first checks the premise that a state install
  routes rows into the same order as `resetObservations` plus `repartitionSubtree`, and that both sum totals from
  the leaves in tree order. If that fails, the test uses a tolerance of 1e-12 and states why.
- E2, exact, same data back: A takes its own x and counts back at a fixed n. Twin B has its totals summed again
  from the leaves. Both run bitwise equal.
- E3: with a derived grid, the split values on every forest, live and saved, are checked against the new cuts
  nearest in value.
- E4: new rows that empty a node in a forest other than 0; that forest collapses, and its tree has the expected
  number of leaves.
- E5, stale pointers: after the swap, the old counts, trials, weights and offsets are overwritten with -1 and NaN
  before the next sweep, so a combiner that still reads them fails.
- E6: a zero-trial row and a weight-0 row past the old n; no NaN in any working response or fit.
- E7: a mask installed before a swap at fixed n is cleared after it.
- E8: n grows and then shrinks, with an offset, a test offset and weights. The width of `combinedTestFits`, the
  effective rows and the replay of saved draws must match a fresh sampler on the new data. A column that first
  gets a missing value draws directions on all K forests, live and saved. A BCF sampler's `setData` returns false
  and leaves it untouched, and so do the A2 cases.
- E9: test_alloc's setData harness gains a multinomial arm: at fixed n with a first offset, the combiner stays on
  its old rows; at a changed n, the behavior is as documented. test_fuzz's multinomial runs gain `OP_SET_DATA`
  with counts, and the multi-forest op mask comment is corrected.

tinytest (test-multinomial-setdata.R, new):

- The R-level twin of E1: A runs on D1 and takes `$setData(D2)`. B is created from A's new data object (its
  grid record included), with A's control and model, and takes `A$state`. `A$run()` and `B$run()` must be
  identical.
- Same data back: the trees and the saved-draw predictions are identical.
- New rows: the dimensions of `$run()`, `predict`, `data@counts` (named, reordered by name), `data@y`, and
  `counts.as.factor` (TRUE kept, FALSE from a count object). A save and load must re-create the sampler with the
  new counts and offsets. A raw `.Call` with a J < K matrix is refused (A5).
- Each refusal in the table, each leaving the sampler as it was (state and data compared). The zero-trial
  warning fires once, counted with `withCallingHandlers`.
- `$setWeights`: whole counts are taken and mirrored, all ones run as none, non-whole or over-cap weights are
  refused, and `updateScale = TRUE` is taken.

Mutants the reviewer runs: loop only forest 0 in `replaceData` (E3, E4 fail); skip the `omega_` resize (fails
under ASan when n grows); resize `omega_` without the 1/4 seed (E6); keep the old `effectiveRows_` or
`activeRows_` (E7); leave any borrowed pointer on the old buffer (E5); drop the K check in the parse helper (the
raw `.Call` case); write `counts.as.factor` as TRUE always (the tinytest record case).

Gates (engine tier, neutral class): tests/cpp under `OPT="-O2 -g -fsanitize=address,undefined"`; the full
tinytest suite at the default ncpu, in one process, against a `--preclean` private library with
`buildInfo()$mode` checked; the three bitwise compares IDENTICAL against benchmarks/baselines/MANIFEST's current
files (equivalence-a11a2451 55/55, bcf-equivalence-38da480c, multinomial-equivalence-80b1c8d4 11/11, counting the
per-scenario lines); the arm64 snapshots unchanged; `Rscript benchmarks/R/multinomial-exact.R quick` passing as
before (it does not call $setData; it checks that the chain refactor left the sampler sound);
`lintr::lint_package()`, `air format --check .`, check-rc-codoc, check-win-drift, check-doc-freshness,
`mutation-battery.R verify-anchors`; composition-matrix.R green. CI on the branch tip: every per-push workflow,
cpp-leak, sanitizers.yaml, equivalence.yaml, and valgrind.yaml with `run=full` (the bridge's owned buffers change
hands). No baseline re-record, no snapshot regeneration, no exact-posterior gate of the posterior-changing class,
no bench compare (no sweep code changes).

## Size

| layer | lines | the ruling's estimate |
|---|---|---|
| engine | about 160 (combiner 50 with comments, chain 70, sampler 25, data 15) | 200 |
| bridge | about 90 (the branch steps around four logistic arms, checks both dimensions, moves five buffers; the weights conduit) | 40 |
| R | about 30 ($setData 20, $setWeights 5, removals) | 20 |
| help | about 30 | (none stated) |
| tests | about 330 (tests/cpp 190, tinytest 140) | 150 |
| total | about 640 | about 410 |

This is about 1.55 times the ruling's estimate. The bridge (2.2 times) and the tests (2.2 times) are well above
it, so by dec-B640 the sizing goes back to the maintainer before a build. The engine is below the estimate. MC1
(b) or (c) adds about 15 to 25 R lines and 30 to 40 test lines.

## Calls for the maintainer

MC1. A factor data object at `$setData`. dec-A504 call 1, kept at the 2026-12-08 close-out, refuses
`s$setData(dbartsData(x2, f2))`. Its reason was that creation's data-object door refuses `dbartsData(x, f)`, and
it moved the question to multinomial-doors (whose board body does not record it). A user who built the sampler
from a factor, `dbarts(x, f, family = "multinomial")`, would write new data that way. The binary sibling takes
it at both doors (finding 8), and `$setResponse` takes the factor itself (dec-B656). Options:

- (a) Refuse, as dec-A504 call 1 kept. No cost. The user builds the one-hot count matrix by hand.
- (b) `$setData` takes a factor data object: one trial per row, labels matched by name to the sampler's
  categories as `factorAsCounts` matches them, a label the sampler lacks refused by name, and the record set to
  factor. The trials-held restriction of dec-B656 does not apply, because here the rows are new. About 15 R and
  30 test lines.
- (c) (b) together with creation's door: `dbarts(dbartsData(x, f), family = "multinomial")` builds, and the
  self-contradicting message goes. About 25 R and 40 test lines. Both data-object doors move together, which was
  the reason given for (a).

Recommendation: (c). The plan builds (a) unless told otherwise.

## Agent calls (the reviewer checks them)

- A1, engine interface: `DataReplacement` carries the counts, and there is one replacement path. Alternative: a
  second `Sampler::setData`, which would duplicate its checks and phases.
- A2, combiner: one new virtual, `replaceRows`, gated by the existing `supportsCountsMutation`, and no new
  predicate. Alternative: a `supportsDataReplacement` predicate, which would give one capability two names. The
  bridge refuses each of the engine's false returns first, so the `!installed` arm's level-code wording cannot be
  reached from R. A tests/cpp case pins the false returns.
- A3, exception guarantee: at a changed n the chain is not settled (documented), and the bridge releases the
  sampler on any exception, as with one forest. At a fixed n, `replaceRows` makes its one allocation (`raw_`)
  before it points anything at the new buffers. A throw in chain c leaves the chains after c as single leaves, on
  their old counts, offsets and mask, while the store holds the new x. That is the mixed state the one-forest path
  leaves (its old y). Alternative: build everything locally and swap, which buys nothing at a changed n, where
  nothing is settled anyway.
- A4: `omega_` is set to 1/4 on every row, which is creation's state. A row whose precision is 0 keeps its omega,
  and `formForestResponse` divides by it, so a 0 there would give 0/0. Alternative: resize only, keeping old values
  for rows that survive. That is also valid, but the E1 twin is then equal only because the stale values are never
  read.
- A5, bridge: one count-parse helper, used by both doors, checks both dimensions: against the matrix's own K at
  creation, and against `shape.numReportedLocations` at the swap. Alternative: an R-side check only, which a raw
  `.Call` bypasses.
- A6: `refuseMultiForestMutation` is narrowed at the `$setData` call site only. `$setModel` and its other callers
  are unchanged. Alternative: a flag argument on the helper.
- A7: `updateScale` and `updateStandardization` at `$setData` are accepted and have nothing to act on (there is
  no range, and the leaf is constant), as a count sampler's `$setResponse` ignores `updateScale`
  (frequency-weights call 61). Alternative: refuse a TRUE, against dec-B661's reading for the mask.
- A8: `$setWeights` takes whole counts and treats all ones as none (dec-A504 call 4). `updateScale = TRUE` is taken
  and derives nothing. Alternative: keep the R refusal, which no ruling of the maintainer's stands behind (it was
  added with the multinomial surface in 2026-08, when only all-ones weights were taken).
- A9: the y handed to `Sampler::setData` is null on this route, since `MultinomialResponse::setData` ignores it.
  `counts.as.factor` comes from the new object's slot. Alternative: always TRUE for a sampler created from a
  factor, which would label counts from a count object as categories.
- A10: omitted weights and category offsets are cleared (dec-A504 call 3). Alternative: keep the sampler's, which
  `setData(s$data)` does not need, since the setters mirror into those slots.
- A11: no new exact-posterior arm. E1's bitwise twin reduces a swapped sampler to a fresh one, which arms 1 to 8 of
  multinomial-exact.R already check. Alternative: an arm 9, arm 3's enumeration reached through a $setData from
  other rows, at about 40 lines and one more quadrature in the weekly run.
