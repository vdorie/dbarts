# setstate-foreign-missing-split: setState repairs a split of the missing values alone

Status: PLANNED 2026-12-11; not critiqued. A builder's slice under dec-B305 and dec-B398, with dec-B378 read
by the state's record of missing columns; no maintainer decision is needed
([Calls made in planning](#calls-made-in-planning)).

agent: one opus implementer; one opus reviewer who runs the mutants under Verification.
rng: NEUTRAL. Only states refused today change; every state that installs today installs bit for bit as now.
window: none; the case is new in 1.0-0 (0.9-34 dropped rows with a missing predictor and had no missing-value
sides, no forceUpdate on setState and no warm start).
budget: about 60 lines of engine code and comments, about 150 of tests.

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
- Cause: in [`Tree::buildFromFlat`](../../src/bartcore/tree.hpp)'s recursion, on a column whose
  `ColumnStore::hasMissing` flag is down, an inline mask of 0 or of every reachable level, and the pooled twin,
  is refused before the canonical-gauge check runs. That check, with the missing position counted reachable
  where `missingReaches` holds in the donor's directions, already accepts the two missing-alone forms and
  refuses every rule that sends all rows one way.
  On a column whose flag is up the same rule is built and left with an empty side, which the caller's
  [`Tree::collapseEmptyNodes`](../../src/bartcore/tree.hpp) merges, and [`Tree::stageFromFlat`](../../src/bartcore/tree.hpp)
  reports as `needsMerge`, which [`Chain::stateIsValid`](../../src/bartcore/chain.hpp) turns into not clean.
- Warm starts cut such a split back before the build: [`FlatTreeCutBack::isOneSided`](../../src/bartcore/tree.hpp)
  leaves the missing position out where the recipient's column never held one, and
  [`cutBackFlatTree`](../../src/bartcore/tree.hpp) merges the subtree at the rows' weighted mean.
- The state already carries what tells the cases apart: [`SamplerStateData`](../../src/bartcore/sampler.hpp)'s
  `missingColumns`, whether each column could hold a missing value when the state was stored, empty where the
  state carries no record. [`Sampler::setState`](../../src/bartcore/sampler.hpp) reads it only to find the
  columns whose sides it draws.
- The refusal came with missingness-first-seen ([setstate-force-update.md](setstate-force-update.md), its A4),
  which read dec-B378's "a column never missing" as the receiving sampler's. The warm-start-by-name audit
  (scratch/warm-start-remap/audit.md, finding 2) found the gap and assigned it here.
- The help already lists "a rule that records a side for missing values on a column that has never held one
  in this sampler" as not clean, and its forced repair as a split with a side no row reaches becoming one leaf
  ([`dbartsSampler$setState`](../../man/dbartsSampler-class.Rd)). Today's error contradicts it.

## Change

1. [`Tree::buildFromFlat`](../../src/bartcore/tree.hpp), [`Tree::stageFromFlat`](../../src/bartcore/tree.hpp)
   take the state's record, `const std::uint8_t* missingRecord`, null for none. On a column whose flag is
   down, the one-way refusal (inline and pooled) applies only where the record says the column could not be
   missing; otherwise the rule goes to the canonical-gauge check as on a flagged column, so a split of the
   missing values alone is built, its direction dropped as today, its empty side left for the caller's merge.
   Rewrite the doc paragraph that says such a rule is malformed, and the sentence in
   [`drawFlatMissingDirections`](../../src/bartcore/tree.hpp) that cites buildFromFlat for no live tree holding
   one: none survives the install's merge.
2. Thread the pointer through [`Chain::stageLiveTree`](../../src/bartcore/chain.hpp),
   [`Chain::stageLiveVarianceTree`](../../src/bartcore/chain.hpp), [`Chain::stateIsValid`](../../src/bartcore/chain.hpp)
   (both its staged and its built-only forms, the latter used across grids),
   [`Chain::setState`](../../src/bartcore/chain.hpp), [`Chain::rebuildLiveForest`](../../src/bartcore/chain.hpp),
   [`Chain::installLiveForestTrees`](../../src/bartcore/chain.hpp), [`Chain::installVarianceTrees`](../../src/bartcore/chain.hpp)
   and [`Chain::donorTreesStage`](../../src/bartcore/chain.hpp). [`Sampler::setState`](../../src/bartcore/sampler.hpp)
   passes `state.missingColumns`, null when empty; [`Sampler::installForests`](../../src/bartcore/sampler.hpp)
   passes the donor's, which changes nothing there, the cut back having run first. No virtual in
   facade.hpp and nothing in inst/include/dbarts/dbarts.h changes.
3. No R, help or NEWS change: the help already states the rule, and setState's forced form is new in 1.0-0.

## Tier, gates, RNG

- Tier: the engine's ([Process by risk](README.md#process-by-risk)): this plan, a blind
  critique, one implementer, one opus review that runs the mutants.
- RNG class neutral: tests/cpp, the full tinytest suite. Also sanitizers on tests/cpp, the arm64
  reproducibility snapshots, the bitwise equivalence trio as feedback, `mutation-battery.R verify-anchors`, and
  the cheap chain (lint_package, air, rc-codoc, win-drift, doc-freshness). No baseline in
  benchmarks/baselines/MANIFEST is re-recorded; no exact gate (a fit object carries nothing new); no
  bench compare (no hot path).

## Tests

- tests/cpp, `testStaleMissingDirectionBuild` in [test_state.cpp](../../tests/cpp/test_state.cpp):
  its "refused" checks on a column never missing take a record saying the column could not be (still
  refused); with a record saying it could, and with none, the inline and pooled missing-alone forms build,
  `stageFromFlat` reports `needsMerge`, and the merge leaves one leaf at
  `Tree::subtreeMergedParameter`'s value. Still refused under any record: a rule sending everything, the missing
  position included, one way; a missing-alone rule beneath a parent that sends missing values the other way;
  a level past the count.
- tests/cpp, a Sampler-level case: a donor sampler's state, its factor holding missing values and a split of
  them alone, into a recipient never missing: unforced false with `notClean` set and the recipient's state
  and next draws unchanged; forced installs, the trees equal to a forced `installForests` of the same donor
  (unit weights); the record edited to "could not": refused in both forms.
- tinytest, beside the fixture "a donor factor that held missing values" in
  [test-warm-start-by-name.R](../../inst/tinytest/test-warm-start-by-name.R) or in
  [test-state-missing-record.R](../../inst/tinytest/test-state-missing-record.R): `setState(st)` FALSE, state
  field and next draws unchanged; forced NULL invisibly, then the state field reinstalls TRUE; the current
  trees equal those of a forced `installTrees(donor)` to `expect_equal`; `attr(st, "missing.columns")` set all
  FALSE gives the error in both forms; the attribute removed gives FALSE and NULL.
- Affected: the seed loop under "Kept rules that send no level right" in
  [test-state-missing-record.R](../../inst/tinytest/test-state-missing-record.R) treats a forced setState's
  error as "not taken"; it may now stop at an earlier seed. Its expectations should hold; the builder reruns
  the file and reports the seed it stops at.
- Mutants: the refusal kept for every record (the new tests fail); the refusal dropped for every record (the
  "could not" tests fail); the missing position not counted reachable (the missing-alone builds fail);
  `needsMerge` not set for an empty side of this rule (unforced returns TRUE).

## Size

About 20 lines in tree.hpp (code and doc), 30 in chain.hpp, 5 in sampler.hpp; about 80 lines of tests/cpp
and 60 of tinytest.

## Calls made in planning

1. A builder's slice, not a decision. dec-B305 puts "a leaf no row reaches" under not clean and keeps errors
   for a state "plainly broken"; dec-B398 (the maintainer: "Repair, as we do elsewhere."); the help states the
   rule. The alternative, recording that setState differs from warm starts, would keep an error the help
   contradicts for a state that is coherent where it was drawn.
2. dec-B378 is read by the state's record: its refusal was to follow from "a state does not record which
   columns can be missing" falling "with dec-B321's record", and the rule it names has "no missing direction",
   where this one has one. The alternative, the receiving sampler's flag, is today's build.
3. Build and merge, not cut back in flat form. The rule then follows the path a flagged column already takes,
   and the merge is the forced setState's existing one. The alternative, running `cutBackFlatTree` on a
   state's trees, would also cut a one-way rule dec-B378 refuses and add a second repair path to setState.
4. A state with no record is read as one whose columns could be missing, as the record's own comment says an
   empty record does ("does not say that none could") and as dec-A165 installed before the record existed.
   The alternative keeps today's refusal for such a state. Only a hand-built state lacks a record.
5. The warm start's staging passes the donor's record too, one rule on every path; passing null there would
   change nothing either.

## Open, not this item

Every repair of a split with a side no row reaches, here and in a warm start, a forced setPredictor and a
restore, makes the whole subtree one leaf (dec-B295, dec-B398). Where one side holds no row, putting the
occupied child in the split's place would keep every row's fit and the subtree's splits. No entry records
that alternative; it would change all of those paths and is the maintainer's to open.
