# setstate-foreign-missing-split: setState repairs a split of the missing values alone

Status: LANDED 2026-12-11 (branch setstate-missing; calls in dec-A529; [Landing note](#landing-note)). Planned
2026-12-11; critiqued blind (build after fixes, within the rulings), revised. A builder's slice under dec-B305 and
dec-B398. Its reading of dec-B378, by the state's record of missing columns, reverses the reading the landed
setstate-force-update plan stated (its A4), and is recorded as an agent call ([Calls made in planning](#calls-made-in-planning)).

agent: one opus implementer; one opus reviewer who runs the mutants under Verification.
rng: NEUTRAL by construction: the change removes a refusal under a condition and adds one refusal before
anything is written, so every state that installs today takes the same code, and the new paths (staging,
merging, the pre-pass) draw no coin. The full suite and the snapshots are the evidence; no dedicated test.
window: none; the case is new in 1.0-0 (0.9-34 dropped rows with a missing predictor and had no missing-value
sides, no forceUpdate on setState and no warm start).
budget: about 80 lines of engine code and comments, about 250 of tests ([Size](#size)).

## Goal

`$setState` of a state whose factor split sends every level reaching it one way and the missing values the
other, into a sampler whose column has never held a missing value, returns FALSE unforced with the sampler
untouched, and installs forced with that split merged into one leaf, as warm starts already do (dec-B295) and as
setState's help already promises. A one-way rule on a column the state's own record says could not be missing
stays an error in both forms (dec-B378).

## Context

- Run for this plan on main (scratch/libs/tmut, shipped mode), the warm-start-by-name test's fixture: a donor
  of 30 trees on a factor with 60 of 200 values missing, a recipient of the same columns with none.
  `setState(st)` and `setState(st, forceUpdate = TRUE)` both stop with "state is not consistent with this
  sampler", the sampler untouched. `installTrees(donor)` and `installTrees(st)` return FALSE;
  `forceUpdate = TRUE` returns NULL, the splits cut back. Of four 3-tree donors, the three holding a split of
  the missing values alone error in setState in both forms (as `getTrees` shows: every level L and missing R;
  every level R and missing L; and, nested, a root sending level d and missing values right above a rule
  sending d right and missing values left), while the fourth, with missing-value sides but no such split,
  returns FALSE and installs forced. On 0.9-34 (scratch/libs/cran) the same frame fits on 140 of its 200
  rows, and `setState` has the one argument `newState`.
- The two flat forms of a split of the missing values alone: (a) every reachable level right, the missing flag
  clear; (b) mask 0, the flag set. Samplers draw both (the critique's runs: 10 root rules of form (a) and 9 of
  form (b) over 15 fits).
- Cause: in [`Tree::buildFromFlat`](../../src/bartcore/tree.hpp)'s recursion, on a column whose
  `ColumnStore::hasMissing` flag is down, an inline mask of 0 or of every reachable level, and the pooled twin,
  is refused before the canonical-gauge check runs. That check, with the missing position counted reachable
  where `missingReaches` holds in the donor's directions, already accepts both forms and refuses every rule
  that sends all rows one way.
  On a column whose flag is up the same rule is built and left with an empty side, which the caller's
  [`Tree::collapseEmptyNodes`](../../src/bartcore/tree.hpp) merges, and [`Tree::stageFromFlat`](../../src/bartcore/tree.hpp)
  reports as `needsMerge`, which [`Chain::stateIsValid`](../../src/bartcore/chain.hpp) turns into not clean.
- Warm starts cut such a split back before the build: [`FlatTreeCutBack::isOneSided`](../../src/bartcore/tree.hpp)
  leaves the missing position out where the recipient's column never held one, and
  [`cutBackFlatTree`](../../src/bartcore/tree.hpp) merges the subtree at the rows' weighted mean. In
  [`Sampler::installForests`](../../src/bartcore/sampler.hpp) the cut back runs on every donor before any
  build, so the build never meets such a split from a warm start.
- The state already carries what tells the cases apart: [`SamplerStateData`](../../src/bartcore/sampler.hpp)'s
  `missingColumns`, whether each column could hold a missing value when the state was stored, empty where the
  state carries no record. [`Sampler::setState`](../../src/bartcore/sampler.hpp) reads it only to find the
  columns whose sides it draws.
- The refusal came with missingness-first-seen ([setstate-force-update.md](setstate-force-update.md), its A4,
  which says "dec-B378's refusal is reached only by a state from another sampler"), and
  [test-state-missing-direction.R](../../inst/tinytest/test-state-missing-direction.R) pins it. The
  warm-start-by-name audit (scratch/warm-start-remap/audit.md, finding 2) found the gap and assigned it here.
- The help already lists "a rule that records a side for missing values on a column that has never held one
  in this sampler" as not clean, and its forced repair as a split with a side no row reaches becoming one leaf
  ([`dbartsSampler$setState`](../../man/dbartsSampler-class.Rd)). Today's error contradicts it.

## Change

The shape is a pre-pass in setState, not a record threaded into the build (call 3 of [Calls made in planning](#calls-made-in-planning)).

1. [`Tree::buildFromFlat`](../../src/bartcore/tree.hpp): the flag-down one-way refusal goes, inline and
   pooled, so a rule on such a column goes to the canonical-gauge check as on a flagged column. A split of the
   missing values alone is built, its direction dropped as today, its empty side left for the caller's merge.
   Rewrite the doc paragraph that calls such a rule malformed: it is built, and refusing a state that
   contradicts its own record is the caller's. The paragraph also names the transient it leaves: an inline
   form (b) rule holds `categoryDirections() == 0` from `dropStaleMissingDirectionsBelow` until the merge,
   a form no path held before. Between build and merge it is read by `Tree::repartitionSubtree` (every row
   left), `Tree::bottomNodesAreOccupied`, the column-mask and interaction walks (variable only) and, unforced,
   `monotoneTreeIsFeasible` in [`Chain::stageLiveTree`](../../src/bartcore/chain.hpp); the reviewer checks no
   other reader sits between. The sentence in [`drawFlatMissingDirections`](../../src/bartcore/tree.hpp) that
   cites buildFromFlat for no live tree holding such a rule is reworded: none survives the install's merge.
2. A free function in tree.hpp beside `FlatTreeCutBack`, whether a well-formed flat tree holds a subset split
   that sends every level reaching it one way (`FlatTreeCutBack::isOneSided(pos, nullptr, nullptr)`) on a
   column whose store flag is down and whose entry in a given record is 0. A tree `walk()` cannot read is
   passed over, for the build to refuse as today.
3. A const Chain method applying it to a state's live mean trees, every forest, and live variance trees.
   [`Sampler::setState`](../../src/bartcore/sampler.hpp) calls it for every chain where `state.missingColumns`
   is not empty, after the generator checks and before the missing-direction completion, so the refusal precedes the
   across-grids and the staged validity check and the install: a hit is the refusal (allValid false, an
   error under either forceUpdate), with nothing written and no coin drawn. Copy and a reload come through
   setState forced and get it too.
4. No R, help or NEWS change: the help already states the rule, and setState's forced form is new in 1.0-0.
   No virtual in facade.hpp and nothing in inst/include/dbarts/dbarts.h changes.

## Tier, gates, RNG

- Tier: the engine's ([Process by risk](README.md#process-by-risk)): this plan, a blind critique (done), one
  implementer, one opus review that runs the mutants.
- RNG class neutral: tests/cpp, the full tinytest suite. Also sanitizers on tests/cpp, the arm64
  reproducibility snapshots, the bitwise equivalence trio as feedback, `mutation-battery.R verify-anchors`, and
  the cheap chain (lint_package, air, rc-codoc, win-drift, doc-freshness). No baseline in
  benchmarks/baselines/MANIFEST is re-recorded; no exact gate (a fit object carries nothing new); no
  bench compare (no hot path).

## Tests

- tests/cpp, `testStaleMissingDirectionBuild` in [test_state.cpp](../../tests/cpp/test_state.cpp): its
  "refused" checks for the two forms on a column never missing become builds, `stageFromFlat` reporting
  `needsMerge` and the merge leaving one leaf at `Tree::subtreeMergedParameter`'s value, inline and pooled.
  Still refused: a rule sending everything, the missing position included, one way; a missing-alone rule
  beneath a parent that sends missing values the other way; a level past the count. The new free function on
  its own: true for both forms where the record entry is 0 and the flag down, false where the entry is 1, and
  false where the flag is up whatever the record, with the factor at column 1 of a store of three and records
  that differ by column.
- tests/cpp, Sampler level: a donor's state, its factor (not at column 0) holding missing values and a split of
  them alone, into a recipient never missing. Unforced false with `notClean` set, the recipient's state and
  next draws unchanged; forced installs, the trees equal to a forced `installForests` of the same donor with
  unit weights, leaf values to a relative tolerance of 1e-12 (a warm start cuts back in flat form and may then
  collapse an emptier ancestor, where setState collapses once top down, so nested merges compose means in
  another order). The record entry for the factor set to 0, the others 1: refused in both forms, the state,
  trees and next draws unchanged. The same three on a heteroscedastic sampler whose variance tree holds the
  split: FALSE, merged forced at `GeometricMerge`'s mean, refused under the edited record.
- tinytest, [test-state-missing-direction.R](../../inst/tinytest/test-state-missing-direction.R) (Affected,
  below), rewritten.
- tinytest, beside the fixture "a donor factor that held missing values" in
  [test-warm-start-by-name.R](../../inst/tinytest/test-warm-start-by-name.R): `setState(st)` FALSE, state
  field and next draws unchanged; forced NULL invisibly, then the state field reinstalls TRUE; the current
  trees equal those of a forced `installTrees(donor)` to `expect_equal`; `attr(st, "missing.columns")` set to
  c(TRUE, FALSE) on (a, f) gives the error in both forms with the sampler untouched, and c(FALSE, TRUE) gives
  FALSE and NULL; the attribute removed gives FALSE and NULL.
- tinytest, across grids: in [test-state-grid-install.R](../../inst/tinytest/test-state-grid-install.R)'s
  manner, a state whose numeric cut points differ from the sampler's, holding a split of f's missing values
  alone, its record for f edited to FALSE: refused, forced or not; with the record as stored, FALSE and NULL.
- tinytest, [test-missingness-first-seen.R](../../inst/tinytest/test-missingness-first-seen.R): after
  "a rule sending every level one way (dec-B378)", `held$setState(oneWay(never))`, whose record says f could
  not be missing, into `held`, whose f is flagged, gives TRUE or FALSE, not an error.

### Affected

- [test-state-missing-direction.R](../../inst/tinytest/test-state-missing-direction.R), the block after "a rule
  that sends every level one way is malformed where the column has never held a missing value": it loops until
  it meets "refused" and "declined", and every refused seed is this item's case (the critique's runs over
  seeds 17 to 40), so it fails after the change. The loop instead meets "declined, with a missing-alone split"
  and "declined, without one" (counting live missing-alone splits on f from `getTrees(current = TRUE)`). The
  first, forced, gives the tree.vars a forced setPredictor fill gives the source, as the existing arm checks.
  The refused arm moves to the same state with `attr(stale, "missing.columns")[2] <- FALSE` (f; x1's entry
  stays TRUE): still "state is not consistent with this sampler" under either forceUpdate, the sampler
  untouched. The header's last sentence becomes: a sampler built over the filled rows has never seen the
  columns missing: it declines the state and, forced, installs it with the directions dropped and a split of
  the missing values alone merged, and refuses it only where the state's own record says the column could not
  be missing.
- [test-state-missing-record.R](../../inst/tinytest/test-state-missing-record.R), the seed loop under "Kept
  rules that send no level right": it moves from seed 3 to seed 1 (seeds 1 and 2 are refused today for live
  missing-alone splits on f, and both hold the kept rules the loop seeks). The checks after the loop depend
  on the draws (`bothSides` of the kept draws' sides after `setData`); the builder reruns the file and reports
  whether they hold at seed 1, fixing the fixture rather than the expectation if not.

### Mutants

- M1: the pre-pass placed after the across-grids branch, or skipped there (the across-grids test fails).
- M2: the pre-pass skips the variance trees (the heteroscedastic case fails).
- M3: the record read at index 0, or by tree or node index (the tests with f off column 0 and records that
  differ by column fail).
- M4: the pre-pass keyed on the record alone, ignoring the store flag (the `held$setState(oneWay(never))`
  check fails).
- M5: the flag-down refusal kept in the build (the new build checks and the declined arms fail); the pre-pass
  dropped (the edited-record refusals fail).
- Reading check for the review, not a mutant: the install is no stricter than the validity check, since both
  run the same build and the pre-pass precedes both, so no install can fail partway and leave a sampler that
  is not untouched (`settleAfterAllocationFailure`).

## Size

About 80 lines of engine code and comments: tree.hpp loses about 12 lines of refusal, gains about 25 for the
free function and about 15 of doc; chain.hpp about 20; sampler.hpp about 10. Tests about 250: tests/cpp about
130, tinytest about 120 (the rewritten block of test-state-missing-direction.R is most of it).

## Calls made in planning

1. A builder's slice, not a decision. dec-B305 puts "a leaf no row reaches" under not clean and keeps errors
   for a state "plainly broken"; dec-B398 (the maintainer: "Repair, as we do elsewhere.", for trees from
   another sampler); the help states the rule. The alternative, recording that setState differs from warm
   starts, would keep an error the help contradicts for a state that is coherent where it was drawn.
2. dec-B378 is read by the state's record: its approved text gives the reason, that dec-A165's install, for "a
   state does not record which columns can be missing", falls "with dec-B321's record"; only the state's record
   can tell a malformed rule from a split of the missing values alone in a foreign state, the receiving
   sampler's flag saying nothing about where the rule was drawn. The rule dec-B378 names is form (a), and the
   reading keeps its purpose: a state that contradicts its own record is still refused. Under it only a
   hand-edited state reaches the refusal, no sampler writing a live missing-alone split on a column its record
   marks never missing. The alternative, the receiving sampler's flag, is today's build and the landed
   setstate-force-update plan's A4. Recorded as an agent call at landing, noting that it reverses A4.
3. The shape: one pre-pass in `Sampler::setState`, reusing `FlatTreeCutBack::isOneSided`, and a build that no
   longer refuses on a flag-down column. The alternative threads the record into the build: about 15
   signatures (`Tree::buildFromFlatBelow`, `buildFromFlat`, `stageFromFlat`, Chain's `stageLiveTree`,
   `stageLiveVarianceTree`, `stateIsValid`, `setState`, `rebuildLiveForest`, `rebuildVarianceForest`,
   `installLiveForestTrees`, `installVarianceTrees`, `installForest`, `installVarianceForest`,
   `placeDonorTrees`, `donorTreesStage`, and the snapshot restore in `installForests`), with no nullptr
   default at the Chain level so a missed site cannot pass silently. The pre-pass keeps the build reading only
   the store and the flat tree (a state's metadata stays out of it), threads nothing, and cannot leave the
   across-grids path, the variance forest or an install path without the record, the gaps the threaded shape
   invites. Its costs: a second walk over the live trees at setState, which is no hot path, and a refusal
   judged outside `stageFromFlat`; the verdict and the install still share one staging routine, which is what
   that design protects.
4. Build and merge, not cut back in flat form. The rule then follows the path a flagged column already takes,
   and the merge is the forced setState's existing one. The alternative, running `cutBackFlatTree` on a
   state's trees, would also cut a one-way rule dec-B378 refuses and add a second repair path to setState.
5. A state with no record is read as one whose columns could be missing: the pre-pass does not run. That is
   what the record's own comment says an empty record means ("does not say that none could") and what
   dec-A165 did before the record existed. The alternative refuses such a state's one-way rules as today.
   Only a hand-built state lacks a record.

## Open, not this item

- Every repair of a split with a side no row reaches, here and in a warm start, a forced setPredictor and a
  restore, makes the whole subtree one leaf (dec-B295, dec-B398). Where one side holds no row, putting the
  occupied child in the split's place would keep every row's fit and the subtree's splits. No entry records
  that alternative; it would change all of those paths and is the maintainer's to open.
- On a column that first becomes able to hold a missing value, a kept form (a) rule can be flipped into one
  sending everything right (the critique's N4); filed as the board item missing-first-seen-form-a, not built here.

## Landing note

Built by one Opus implementer and reviewed by one Opus reviewer with mutants; the review's verdict was LAND after
fixes, then LAND on the fix round. Calls in dec-A529. RNG class neutral: the four arm64 snapshot files and the
equivalence trio are bitwise. Where the plan was wrong or silent:

- It named one tinytest file to rewrite and missed the loop in test-state-missing-direction.R, which the blind
  critique found; the loop now meets "declined, with a missing-alone split" and "declined, without one".
- The plan's M4 (the pre-pass keyed on the record alone) is equivalent at the setState level: the store-flag
  condition in `flatTreeContradictsMissingRecord` is pinned by a tests/cpp unit check instead.
- The reviewer's mutants R2 (chain 0 only), R3 (forest 0 only) and R5 (no mask channel) passed every first-build
  test; `testMissingRecordEveryTree` now pins them, and R7 (an ordinal split at a threshold of 0 read as an empty
  mask) in `testMissingRecordContradiction`.
- Size: engine 86 lines added and 31 removed against about 80; tests/cpp 336 added against about 130, for the twin
  and tolerance helpers and the merge pins.
- Not built: the flip of a kept form (a) rule on a column's first missing value (board item missing-first-seen-form-a).
