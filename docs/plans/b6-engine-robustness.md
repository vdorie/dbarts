# b6-engine-robustness: refusals, messages, a tally and tests the engine owes, no draw moved

Status: PLANNED 2026-12-10, on the stack top 1976d6ecb (threaded-chains, batches e and f, the 2026-12-08
close-out fixes; B5 landed). One question for the maintainer
([Question for the maintainer](#question-for-the-maintainer)); two of the nine items close without a build
([Closed without a build](#closed-without-a-build)).

agent: one opus implementer; one opus reviewer who runs the mutants under Verification.
rng: NEUTRAL for every commit, bit for bit; [What moves](#what-moves) says how each claim is checked.
window: none; every change is to code new in 1.0-0 or to tests.
budget: about 550 lines, 120 of them engine ([Size](#size)); `--preclean` on every install (a
`ResponseModel` virtual changes signature).

## Goal

The engine refuses a monotone direction it cannot honor instead of dropping it; every allocation failure inside
a monotone order count reads as the count's message; the slow-count tally records sizes whatever the clock
reads; a binomial response takes its new trials in its data call (dec-B726); the main build of tests/cpp is
free of compiler warnings; and two gaps in tests/cpp are closed: a refused warm start is checked to leave the
sampler as it was, and the mutation fuzzer reaches the completion of saved draws. No draw moves.

## Context

Every premise below was read on the stack top 1976d6ecb in the worktree .claude/worktrees/b6-plan. The two
runs used the library scratch/libs/s4b-initr-main (built 2026-12-10 from main, shipped mode); the stack's
src diff against main touches no missing-value code. Probe scripts are in scratch/b6-plan/probes.

| item (board) | status on 1976d6ecb | rulings |
|---|---|---|
| monotone-factor-direction-host | open; the "flat C entry points" half is stale | none |
| monotone-count-alloc-message | half open, half fixed | dec-B149, dec-A426 |
| monotone-slow-count-test-intermittent | open; the item's reading of the cause is wrong | dec-B149 |
| binomial-trials-with-response-data | open | dec-B726 (revises I6 of dec-A276) |
| clang-warnings-main-build | open | none |
| warm-start-undo-test | partly covered since 71d2ec2d0 | dec-A211 (context only) |
| mutation-fuzzer-completion-gap | open | dec-A425 |
| partial-update-missing-gauge | stale: the ruling went the other way | dec-B321 |
| engine-sd-install-repeat-check | Done 2026-12-04, no defect; nothing rides | dec-A477 call 12 |

- Factor direction. [`monotoneConstraintIsActive`](../../src/bartcore/facade.hpp) returns false as soon as a
  nonzero direction sits on a subset-splitting column, so
  [`createSampler`](../../src/bartcore/facade.hpp) builds the unconstrained constant leaf and the whole
  constraint is dropped; [`varianceForestIsRefused`](../../src/bartcore/facade.hpp) reads the same answer and so
  admits a variance forest beside it. [`createSamplerOverStore`](../../src/bartcore/facade.hpp),
  [`createAmplitudeSampler`](../../src/bartcore/facade.hpp) and
  [`createMultinomialSampler`](../../src/bartcore/facade.hpp) never read `monotoneDirections` at all, so any
  direction is dropped there. No R door reaches these: monotone-doors.R shows R refusing a direction on a
  factor ([`resolveMonotone`](../../R/model.R)), and a multinomial fit with one, and the bridge refuses one on
  several forests. The flat C API has no creation entry
  (["There is no creation entry here"](../../inst/include/dbarts/dbarts.h)), so the item's "flat C entry
  points" have nothing to refuse; the defect is in the engine's factories, which tests/cpp and any other
  caller drive directly.
- Allocation message. [`CountOutOfMemory`](../../src/bartcore/model.hpp) is thrown only from
  `MonotoneConstantGaussianLeaf::logNormalizerRatio`. `prepareLogNormalizerRatio` (which builds the order
  through [`buildMonotoneLeafOrder`](../../src/bartcore/model.hpp)) and
  [`monotoneDrawPriorLeaves`](../../src/bartcore/model.hpp), the exact prior leaf draw, still surface
  "std::bad_alloc"; test-monotone.R pins that text for `$sampleLeafParametersFromPrior()`
  (["bad_alloc"](../../inst/tinytest/test-monotone.R)). The item's second half, a store half-written when the
  fits are re-summed, was fixed by the engine-03 settle (e65f64473, 06abf964b, 97809caad;
  [`settleAfterAllocationFailure`](../../src/bartcore/chain.hpp)), after the item was filed on 2026-09-30.
  The prior leaf draw counts under both priors, "leaf" and "joint", so the count's sentence, which names
  `prior = "joint"` as a remedy, is wrong for it under "joint": the question below.
- Slow-count flake. The check in [`testMonotoneCountInterrupt`](../../tests/cpp/test_monotone.cpp) asks that
  `slowestLeaves >= 2`. That field is the size of the union of the move pair's components, at least 2 for any
  pair (two leaves, each in a component of size at least 1, or one component holding both), so "a stump's
  count can win" cannot fail it. What can: [`SlowCountTally`](../../src/bartcore/model.hpp)'s `note` keeps
  sizes only for a count strictly slower than `slowestSeconds`, which starts at 0, so when every count under the
  test's negative threshold measures 0 seconds on the steady clock (a trivial pair returns before counting), the
  tally holds `slowCounts > 0` with `slowestLeaves == 0` and `slowestDownSets == 0`. `add` has the same tie. In
  a shipped run the threshold is about one second, so a noted count always reads more than 0 and nothing a user
  sees changes. Read from the source, not reproduced: the builder reproduces it before fixing (a tally fed
  `note(0.0, 3, 5)` fails today, deterministically).
- Binomial trials. `ResponseModel::setTrials` names the trials that `LogisticResponse::setData` then reads;
  the chain's data replacement calls the two in that order from one site, and nothing else calls
  `setTrials`. As dec-B726 rules, the trials go to `setData` and `setDataInScale` as an argument, null for
  every other family, and `setTrials` is deleted.
- Warnings. Two partial aggregate initializations, `WholeMatrixUpdate strategy{...}` and
  `SubsetUpdate strategy{...}` in `Sampler`'s predictor transaction, leave
  [`WholeMatrixUpdate`](../../src/bartcore/sampler.hpp)'s `oldCodes` and
  [`SubsetUpdate`](../../src/bartcore/sampler.hpp)'s `oldHasMissing` first among the fields not named, which
  clang's `-Wmissing-field-initializers` (in `-Wextra`, which tests/cpp's Makefile sets) reports in every
  translation unit; [`bruteForcePerCut`](../../tests/cpp/test_scan.cpp) sets `lwz2` and `rwz2` and never reads
  them. The unused variable in test_sampler.cpp was not located without a build; the builder's first build
  lists all ten.
- Warm-start undo. [`Sampler::installForests`](../../src/bartcore/sampler.hpp) snapshots each chain and
  `restoreTouched` sets the touched ones back, on an exception and on a rebuild that fails after the
  pre-checks. Since 71d2ec2d0 (2026-11-07, after the item was filed on 2026-10-02) test_alloc's harness
  ([`failEachAllocation`](../../tests/cpp/test_alloc.cpp), the warm-start arms of
  [`runLeafArms`](../../tests/cpp/test_alloc.cpp) and the across-grids arm) fails every allocation of a warm
  start, so the exception path runs; it checks the sampler is consistent (totals, tables, routing, a state that
  installs, a sweep after), not that it equals the sampler before the call. The `rebuildFailed` branch is not
  reached by any test.
- Fuzzer gap. [`fuzzDrive`](../../tests/cpp/test_fuzz.cpp)'s samplers set no `numSamplesToStore`, so they
  hold no saved draws, and a mutant of the saved-draw half of
  [`Chain::completeMissingDirections`](../../src/bartcore/chain.hpp) (its loop over `kept.count`) is caught only
  by [`testStateMissingRecord`](../../tests/cpp/test_sampler.cpp) (dec-A425's review).
- Missing gauge. The item (filed 2026-10-05) asks that a partial update lowering a column's last missing value
  lower its flag. dec-B321 (2026-10-08) ruled the opposite, "first time seen, then ever after", and
  acf6a6fd3 and 13cb695da built it: the flag never falls while the store lives
  ([`hasMissing`](../../src/bartcore/data.hpp)), and the data object records the columns seen missing, so a
  copy carries them. partial-gauge.R: a column with 29 missing values, 50 trees, one chain; 36 rules with a
  missing side before the fill, 36 live after a partial update fills every value, 36 on `copy()`, and the next
  seeded draws of the live sampler and the copy identical. The copy no longer drops anything.
- sd install. The board says a fix from engine-sd-install-repeat-check rides here; its Done note says the
  install is bitwise idempotent in every case probed, no defect, no fix, and a pin is owed only if the skip in
  `statedForestSds` is ever dropped. Nothing rides.

## Closed without a build

- partial-update-missing-gauge: closed as stale under dec-B321, with partial-gauge.R's numbers. Building it
  would contradict the ruling and move draws: a column flagged 0 consumes no missing-direction draw
  ([`hasMissing`](../../src/bartcore/data.hpp)'s invariant), so lowering a flag changes what every later
  proposal on the column draws.
- engine-sd-install-repeat-check: already Done; its board line in b6-engine-robustness is corrected.

## Question for the maintainer

Q1. What does an allocation failure in a prior draw of a monotone tree's leaf values say? It is reached by
`$sampleLeafParametersFromPrior()` and `samplePriorPredictive()`, under either prior; today it reads
"std::bad_alloc".

- (a) The move's sentence as it stands: "out of memory counting a monotone tree's leaf order under
  prior = \"leaf\"; use more trees or prior = \"joint\"". Wrong under "joint", which this draw also counts.
- (b) Its own sentence naming what applies to a prior draw under either prior, the tree's size: "out of memory
  counting a monotone tree's leaf order to draw its leaf values from the prior; the tree has too many leaves
  related by the constraint: use more trees, or a tree prior that grows smaller trees (a lower base or a
  higher power)". Recommended. "More trees" shrinks the trees `$sampleLeafParametersFromPrior()` is given
  after a fit; the tree prior is the only remedy for `samplePriorPredictive()`'s trees, so both are named.
- (c) Leave the prior draw's "std::bad_alloc" and convert only the order build inside a move.

The build takes (b) unless the maintainer answers otherwise; the text is one string in the engine either way.

## Design

1. Factor direction. One predicate, `monotoneDirectionsAreRefused(options, numPredictors, splitsBySubset)`:
   true where a nonzero direction sits on a subset-splitting column. `monotoneConstraintIsActive` becomes "any
   nonzero direction" with no early false. `createSampler` returns null on a refused direction before anything
   else, as it does for a refused variance forest; `createSamplerOverStore`, `createAmplitudeSampler` and
   `createMultinomialSampler`, which have no monotone instantiation, return null on any active direction, so no
   factory drops one. The bridge already words a null from `createSamplerOrRaise`; R never reaches it.
2. Allocation message. A second type beside `CountOutOfMemory` for the prior draw (or one type carrying which
   sentence, the builder's choice), thrown by converting `std::bad_alloc` in `drawFromPriorForTree`; the
   conversion in the move widens to cover `prepareLogNormalizerRatio`. Both stay `std::bad_alloc`s, so every
   handler, the settle and the bridge's guard see them as before. No conversion outside a count (the "joint"
   structure draw allocates but counts nothing; its bare message stays).
3. Tally. `note` keeps sizes on the first noted count whatever its time, and on any strictly slower one after;
   `add` takes the other's sizes where this tally has noted none. The fields mean what they meant.
4. Trials. `ResponseModel::setData(y, offset, weights, trials, n, sigmaInOut)` and `setDataInScale` likewise;
   every override takes and ignores it but `LogisticResponse`, which replaces its pointer where it holds trials,
   and the aft and Student-t wrappers, which pass null to their gaussian. The chain passes
   `replacement.trials`; `setTrials` is deleted. The sampler's existing refusal of trials to a response that
   holds none (and none to one that does) stays the only check.
5. Warnings. Named fields in the two strategy structs (a constructor taking the four or two arguments, or
   default member initializers where clang accepts them as initialized), the two dead sums removed from
   `bruteForcePerCut`, the unused variable in test_sampler.cpp removed. No `-Werror` added (calls).
6. Warm start. test_alloc's warm-start arms add, for each failed allocation, that the sampler's state equals
   its state before the call (trees, leaf values, sigma, k, DART state, transform, generators) and that its next
   sweep's draws equal those of a twin given the same start state that never saw the call. For the
   `rebuildFailed` branch, a test knob beside [`TestStoreHooks`](../../src/bartcore/data.hpp):
   `failInstallAt`, a count read once per `Chain::installForest` call (one relaxed load, off every hot path),
   which makes the Nth install return false; a tests/cpp case arms it at each N over a two-chain sampler and
   checks the same equalities and the `rebuildFailed` result.
7. Fuzzer. The dense configurations keep saved draws (`numSamplesToStore` of a few), the op stream records
   at least one draw before the arrival, and the state read before the arrival is checked as now, its saved
   draws included. The style notes of dec-A425's review are taken at the same time: the epilogue of `fuzzDrive`
   as a named function, and the sparse configurations either run the completion check or say in the test why
   they cannot. A mutation-battery entry for the saved-draw completion, killed by tests/cpp.

## What moves

Nothing, by item:

- Factor direction: refuses only inputs R never sends; every fit R makes builds the same sampler.
- Allocation message and the order build's conversion: a catch and a throw on the failure path; the try adds
  no instruction to the path that does not throw (table-based unwinding).
- Tally: written only for a count over the threshold; reads no generator.
- Trials: the same two writes in the same order, inside one call.
- Warnings, warm start, fuzzer: tests, one test knob read on a cold path, and two struct initializations.

Checked, not argued: after every commit the trio on the reference build, `--bitwise --strict-coverage`,
identical on all 55, 19 and 11 scenarios against equivalence-a11a2451.rds, bcf-equivalence-38da480c.rds and
multinomial-equivalence-80b1c8d4.rds (benchmarks/baselines/MANIFEST, current); the four reproducibility
snapshot files unchanged; the fuzz digests of the 70 op streams unchanged at 5 seeds except where commit 7
changes the streams on purpose (its own before/after reported). No re-record, no MANIFEST row.

## Constraints

- No change to `inst/include/dbarts/dbarts.h`; the C API hash does not move; no consumer suite is owed.
- `--preclean` on every install: `ResponseModel`'s virtual `setData` changes signature.
- Engine code R-agnostic; texts the engine throws are its own, as `CountOutOfMemory`'s is.
- No hot-path change (Design 2 and 6 say why), so no bench-sampler run.
- Out of scope: the "joint" structure draw's allocation failures; lowering missing flags (dec-B321); a pin of a
  repeated sd install.

## Steps

One commit each, in this order (each NEUTRAL; the cheap ones first so the warning count is clean for the rest):

1. Warnings (clang-warnings-main-build): sampler.hpp, test_scan.cpp, test_sampler.cpp. The first build lists
   the ten warnings on macOS clang; after it, none, and none new under the CI gcc.
2. Factor direction (monotone-factor-direction-host): facade.hpp; tests/cpp in test_monotone.cpp.
3. Tally (monotone-slow-count-test-intermittent): model.hpp `SlowCountTally`; tests/cpp a direct tally test
   and the existing check kept.
4. Allocation message (monotone-count-alloc-message), on Q1's answer: model.hpp; tests/cpp in
   test_monotone.cpp and test_alloc.cpp's monotone arm; test-monotone.R's pin moved from "bad_alloc" to the
   new sentence. No NEWS (monotone constraints are new in 1.0-0).
5. Trials (binomial-trials-with-response-data): model.hpp, chain.hpp; tests/cpp in test_frequency.cpp.
6. Warm start (warm-start-undo-test): the knob in data.hpp or chain.hpp; test_alloc.cpp.
7. Fuzzer (mutation-fuzzer-completion-gap): test_fuzz.cpp; benchmarks/R/mutation-battery.R entry.

Records at landing: the ledger entry, this plan's Status and Landing note, the board items Done (seven built,
partial-update-missing-gauge closed as stale, b6-engine-robustness itself). The body of
monotone-slow-count-test-intermittent carries a paragraph that belongs to gp-kept-draw-kernel (dec-B237,
after 1.0-0), merged when the TODO moved to the board and on no item of its own: it moves to a new board item
before this one closes.

## Verification

Pins (tests/cpp unless named), each failing without its commit:

- Factor direction: `createSampler` with a direction on a subset-splitting column returns null, alone and
  beside a variance forest; an ordered factor's direction still builds the monotone leaf; each other factory
  returns null on any direction.
- Tally: `note(0.0, 3, 5)` on a fresh tally keeps 3 and 5; `add` of such a tally into an empty one keeps them;
  a strictly slower count still replaces them.
- Allocation message: `failNextCount` before `sampleNodeParametersFromPrior` throws the prior draw's sentence
  under both priors; test_alloc's monotone arm requires every failed allocation of the prior leaf draw and of a
  sweep under "leaf" to read as a count's sentence, which reaches the order build with no new knob;
  test-monotone.R the same through R.
- Trials: a setData with new trials at the same and at a larger row count leaves the response's log-likelihood
  at given fits equal, bit for bit, to that of a sampler created on the new data; `testBinomialReadOffs`
  unchanged.
- Warm start: the equalities of Design 6 at every N, for the exception path and the `rebuildFailed` path.
- Fuzzer: completions with saved draws counted in the tally line and required nonzero at one seed.

Mutants (the reviewer runs each; each must fail a pin above, not only an older test):

1. `createSampler`'s new refusal removed. 2. `createSamplerOverStore`'s removed.
3. `note` reverted. 4. `add` reverted.
5. The prior draw's conversion removed. 6. The move's conversion narrowed back to the ratio.
7. `LogisticResponse::setData` ignoring the trials argument.
8. `restoreTouched()` removed from the catch. 9. Removed from the `rebuildFailed` branch.
10. The saved-draw loop in `Chain::completeMissingDirections` skipped: the fuzz must fail on its own, with
    `testStateMissingRecord` disabled for the run.

Gates (engine tier, NEUTRAL): tests/cpp plain, under ASan and UBSan
(`ASAN_OPTIONS=detect_container_overflow=0`), and under TSan for the threaded suites once on the tip (commits 3
and 6 touch a tally merged across chains and a chain install); the full suite at default ncpu; the reference
build (`--preclean --configure-args=--enable-reference-build`): the four reproducibility files and the trio
bitwise as in What moves; lint_package, air, rc-codoc, win-drift, doc-freshness,
`mutation-battery.R verify-anchors`. No exact gates (nothing a fit carries changes). CI on the tip: every
per-push workflow (cpp-tests with its leak and TSan jobs), equivalence.yaml and sanitizers by dispatch.

## Size

About 120 engine lines (facade 25, model 45, chain 15, sampler 10, the knob 15, the wrappers' signatures 10),
380 tests/cpp (fuzzer 110, warm start 130, factories 50, trials 40, tally and message 50), 5 tinytest, 15
battery: about 520 to 550. Implementer about 8 agent-hours as estimated, 12 to 16 at the usual 1.5 to 2 times
(the fuzzer and the warm-start equalities are where it runs over); review with mutants 4 to 6; gates about 2
hours of wall time, not concurrent with another suite.

## Calls made in planning

1. The slice takes the engine tier (blind critique, opus review with mutants) though no draw moves; the
   alternative, the R-surface tier, fits no engine diff.
2. partial-update-missing-gauge closed as stale under dec-B321 rather than built or brought to the
   maintainer; the alternative, asking, re-asks a ruling.
3. Every engine factory refuses a direction it cannot honor, not `createSampler` alone; the alternative, the
   item's one site, leaves three factories dropping directions.
4. A null return, the factories' existing refusal, rather than a new error type; the alternative names the
   column, which no R user can reach.
5. The tally fixed in `note` and `add` rather than the test pinned on something else; the alternative leaves a
   tally that can report sizes of 0 beside a count.
6. A test knob for the `rebuildFailed` branch (one relaxed load per install); the alternative covers only the
   exception path, leaving mutant 9 alive.
7. The order build's conversion pinned through test_alloc's every-allocation harness, not a new knob in
   `buildMonotoneLeafOrder`.
8. No `-Werror` in tests/cpp; the alternative turns a new compiler's new warning into a red CI run unrelated to
   the change that meets it.
9. No bench-sampler run: no change on a path a sweep takes when nothing throws.
10. The gp-kept-draw-kernel paragraph moves to its own board item at landing.
