# b6-engine-robustness: refusals, messages, a tally and tests the engine owes, no draw moved

Status: LANDED 2026-12-10 (landed with a71f3027d; dec-A514). Planned the same day on the stack top 1976d6ecb
(threaded-chains, batches e and f, the 2026-12-08 close-out fixes; B5 landed) and revised after its blind
critique. No question for the maintainer: the one message the slice writes is worded as an agent call
([Calls made in planning](#calls-made-in-planning), call 11). Two of the nine items close without a build
([Closed without a build](#closed-without-a-build)).

agent: one opus implementer; one opus reviewer who runs the mutants under Verification.
rng: NEUTRAL for every commit, bit for bit; [What moves](#what-moves) says how each claim is checked.
window: none; every change is to code new in 1.0-0 or to tests.
budget: about 550 lines, 120 of them engine ([Size](#size)); `--preclean` on every install (a
`ResponseModel` virtual changes signature).

## Goal

The engine refuses a monotone direction it cannot honor instead of dropping it; an allocation failure while a
move or a prior leaf draw orders and counts a monotone tree's leaves reads as a sentence naming the cause; the
slow-count test checks what the clock does not choose, and the tally records sizes whatever the clock reads; a binomial response takes its new trials in its data call (dec-B726); the main build of tests/cpp is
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

- Factor direction. [`monotoneConstraintIsActive`](../../src/bartcore/factory.hpp) returns false as soon as a
  nonzero direction sits on a subset-splitting column, so
  [`createSampler`](../../src/bartcore/factory.hpp) builds the unconstrained constant leaf and the whole
  constraint is dropped; retired: [`varianceForestIsRefused`](../../src/bartcore/factory.hpp) reads the same answer and so
  admits a variance forest beside it. [`createSamplerOverStore`](../../src/bartcore/factory.hpp),
  [`createAmplitudeSampler`](../../src/bartcore/factory.hpp) and
  [`createMultinomialSampler`](../../src/bartcore/factory.hpp) never read `monotoneDirections` at all, so any
  direction is dropped there; so does `createSampler`'s own branch for leaf covariates, which builds the linear
  or gp leaf (neither has a monotone instantiation) without reading the directions (R refuses that combination
  first, ["monotone constraints require the constant leaf"](../../R/model.R)). No R door reaches these: monotone-doors.R shows R refusing a direction on a
  factor ([`resolveMonotone`](../../R/model.R)), and a multinomial fit with one, and the bridge refuses one on
  several forests. The flat C API has no creation entry
  (retired: ["There is no creation entry here"](../../inst/include/dbarts/dbarts.h)), so the item's "flat C entry
  points" have nothing to refuse; the defect is in the engine's factories, which tests/cpp and any other
  caller drive directly. The bridge's texts for a null from the factories are stale: its comment says only
  the flat C API reaches the null, and its two texts, "invalid sampler specification: ..." at creation and
  "invalid leaf covariate designation; ..." at an xbart fold, would misname a refused direction; and its
  storage = "single" refusal calls the monotone leaf "not yet R-exposed"
  (in [src/sampler_build.cpp](../../src/sampler_build.cpp); monotone leaves take it now).
- Allocation message. [`CountOutOfMemory`](../../src/bartcore/model.hpp) is thrown only from
  `MonotoneConstantGaussianLeaf::logNormalizerRatio`. `prepareLogNormalizerRatio` (which builds the order
  through [`buildMonotoneLeafOrder`](../../src/bartcore/model.hpp)) and
  [`monotoneDrawPriorLeaves`](../../src/bartcore/model.hpp), the exact prior leaf draw, still surface
  "std::bad_alloc"; test-monotone.R pins that text for `$sampleLeafParametersFromPrior()`
  (`"bad_alloc"`, a pin this plan's step 4 replaces). The item's second half, a store half-written when the
  fits are re-summed, was fixed by the engine-03 settle (e65f64473, 06abf964b, 97809caad;
  [`settleAfterAllocationFailure`](../../src/bartcore/chain.hpp)), after the item was filed on 2026-09-30.
  The prior leaf draw counts under both priors, "leaf" and "joint", so the count's sentence, which names
  `prior = "joint"` as a remedy, is wrong for it under "joint"; it takes a sentence of its own (call 11).
- Slow-count flake. The check in [`testMonotoneCountInterrupt`](../../tests/cpp/test_monotone.cpp) is
  `slowCounts > 0 && slowestLeaves >= 2 && slowestDownSets > 0 && slowestSeconds >= 0.0` over 20 sweeps of a
  sampler with directions {1, 0}. `slowestLeaves`, the size of the union of the move pair's components, is at
  least 2 for any pair. `slowestDownSets` is not: a split on the unconstrained x2 leaves two isolated leaves, for
  which [`monotoneLogPairRatio`](../../src/bartcore/model.hpp) takes its `first.size == 1 && second.size == 1`
  branch and counts nothing, so `note(seconds, 2, 0)`. When such a count of a few tens of nanoseconds reads as
  the slowest (a preemption inside it), the down-sets clause fails: the item's "a stump's count can win", right
  in substance, the wrong clause named. A second, less likely route: [`SlowCountTally`](../../src/bartcore/model.hpp)'s
  `note` keeps sizes only for a count strictly slower than `slowestSeconds`, which starts at 0, so if every
  noted count measured 0 seconds the sizes stay 0; `add`, and R's `mergeSlowCountTallies`
  ([`mergeSlowCountTallies`](../../R/bartcore.R)), have the same tie. In a shipped run the threshold is about one
  second, so a noted count always reads more than 0. Both read from the source, not reproduced; step 3 reproduces
  first.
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

## Design

1. Factor direction. One predicate, `monotoneDirectionsAreRefused(options, numPredictors, splitsBySubset)`:
   true where a nonzero direction sits on a subset-splitting column, or where any nonzero direction comes with
   leaf covariates. `monotoneConstraintIsActive` becomes "any nonzero direction" with no early false.
   `createSampler` returns null on a refused direction before anything else, as it does for a refused variance
   forest; `createSamplerOverStore`, `createAmplitudeSampler` and `createMultinomialSampler`, which have no
   monotone instantiation, return null on any active direction, so no factory drops one. In the bridge, the
   null's comment says what reaches it now (a caller of the engine other than the R surface: tests/cpp, or a
   future one; not the flat C API, which creates nothing), the creation text names a refused monotone direction
   among its causes, the fold text names any refused composition rather than only a designation, and the
   storage = "single" comment drops "not yet R-exposed". None of these is reachable from R.
2. Allocation message. `CountOutOfMemory` carries a site, an enum of two values (`move`, `priorDraw`), and
   `what()` returns the site's sentence: the move's as it stands, and for the prior draw call 11's sentence.
   The move's conversion widens from `logNormalizerRatio` to `prepareLogNormalizerRatio` as well; the prior
   draw's wraps `drawFromPriorForTree`. Both remain `std::bad_alloc`s, so every handler, the settle and the
   bridge's guard see them as before. The conversion covers everything those three calls allocate for one
   tree: the order build, the count, and the vectors beside the count (the prior draw's `drawn` among them),
   not only the count itself. Outside those calls nothing is converted: the rest of a sweep,
   `drawNodeParametersFromPrior`'s own allocations, and the "joint" structure draw keep the bare message.
3. Tally. The test changes so the clock does not choose what it checks: the tally block runs on its own sampler
   with directions {1, 1}, the fixture otherwise as now. Every split is then constrained, so a pair's two leaves
   share a component and every noted count has at least 2 leaves and at least 1 down-set, whichever count is
   slowest. Chosen over dropping the down-sets clause where `slowestLeaves == 2`, which keeps a clause that holds
   only sometimes and weakens the pin. The tie is fixed too, so the test is clock-free even if every count read
   0 seconds: `note` keeps sizes on the first noted count whatever its time and on any strictly slower one
   after; `add` takes the other's sizes where this tally has noted none; `mergeSlowCountTallies` in R takes `b`
   where `a` has noted none, so the engine and R merge alike. The fields mean what they meant; a shipped run,
   whose noted counts all read more than a second, reads the same.
4. Trials. `ResponseModel::setData(y, offset, weights, trials, n, sigmaInOut)` and `setDataInScale` likewise;
   every override takes and ignores it but `LogisticResponse`, which replaces its pointer where it holds trials,
   and the aft and Student-t wrappers, which pass null to their gaussian. The chain passes
   `replacement.trials`; `setTrials` is deleted. The sampler's existing refusal of trials to a response that
   holds none (and none to one that does) stays the only check.
5. Warnings. Named fields in the two strategy structs (a constructor taking the four or two arguments, or
   default member initializers where clang accepts them as initialized), the two dead sums removed from
   `bruteForcePerCut`, the unused variable in test_sampler.cpp removed. No `-Werror` added (calls).
6. Warm start. The twin is a sampler given `setState` of the same start state and never the call:
   `restoreTouched` rebuilds the fits from flattened trees, so only a twin built the same way can match bit for
   bit. test_alloc's warm-start arms add, for each failed allocation, that the whole state `getState` returns
   (latents and the variance forest included, not a chosen list) equals the twin's, and that the next sweep's
   draws equal the twin's. For the `rebuildFailed` branch, a compile-time switch defined only in tests/cpp's
   Makefile, as `BARTCORE_MOVE_CENSUS` is ([`BARTCORE_MOVE_CENSUS`](../../src/bartcore/moves.hpp)): under
   `BARTCORE_TEST_INSTALL_FAULT`, chain.hpp's `Chain::installForest` returns false at a test-set call count,
   after `rebuildLiveForest` has written the forest, so the chain it fails on is half-written. The package build
   never defines it, so shipped code holds no test path. A tests/cpp case arms it at each N over a two-chain
   sampler and checks the same equalities and the `rebuildFailed` result.
7. Fuzzer. The op streams and their 70 digests stay as they are. The saved draws come in the epilogue, after
   the digest: before the column's first missing value arrives, the sampler turns on tree storage
   (`setTreeStorage`) and records a few draws, and the state read before the arrival is checked as now, its
   saved draws included. If turning storage on there cannot be done without moving a stream, new
   configurations carry the saved draws instead, and the builder says so before building. The style notes of
   dec-A425's review are taken at the same time: the epilogue of `fuzzDrive` as a named function, and the sparse
   configurations either run the completion check or say in the test why they cannot. A mutation-battery entry
   for the saved-draw completion, killed by tests/cpp.

## What moves

Nothing, by item:

- Factor direction: refuses only inputs R never sends; every fit R makes builds the same sampler.
- Allocation message and the order build's conversion: a catch and a throw on the failure path; the try adds
  no instruction to the path that does not throw (table-based unwinding).
- Tally: written only for a count over the threshold; reads no generator; R's merge changes only on a tie.
- Trials: the same two writes in the same order, inside one call.
- Warnings, warm start, fuzzer: tests, a switch compiled only into tests/cpp, two struct initializations,
  and bridge texts R cannot reach.

Checked, not argued, once on the tip: the trio on the reference build, `--bitwise --strict-coverage`,
identical on all 55, 19 and 11 scenarios against equivalence-a11a2451.rds, bcf-equivalence-38da480c.rds and
multinomial-equivalence-80b1c8d4.rds (benchmarks/baselines/MANIFEST, current), and the four reproducibility
snapshot files unchanged; on a failure, bisect the commits. The fuzz digests of the 70 op streams unchanged at 5
seeds after every commit, commit 7 included. No re-record, no MANIFEST row.

## Constraints

- No change to `inst/include/dbarts/dbarts.h`; the C API hash does not move; no consumer suite is owed.
- `--preclean` on every install: `ResponseModel`'s virtual `setData` changes signature.
- Engine code R-agnostic; texts the engine throws are its own, as `CountOutOfMemory`'s is.
- No hot-path change (Design 2 says why; Design 6's switch is not in the package build), so no bench-sampler
  run.
- Out of scope: the "joint" structure draw's allocation failures; lowering missing flags (dec-B321); a pin of a
  repeated sd install.

## Steps

One commit each, in this order (each NEUTRAL; the cheap ones first so the warning count is clean for the rest):

1. Warnings (clang-warnings-main-build): sampler.hpp, test_scan.cpp, test_sampler.cpp. The first build lists
   the ten warnings on macOS clang; after it, none, and none new under the CI gcc.
2. Factor direction (monotone-factor-direction-host): facade.hpp; the bridge's comment and two texts and the
   storage comment (R_interface_bartcore.cpp); tests/cpp in test_monotone.cpp.
3. Tally (monotone-slow-count-test-intermittent). First the two reproductions, reported before any fix: (i) the
   failing check's message carries the tally's four fields, and `./test_bartcore monotone` (the driver takes a
   filter) loops until it fails, which shows the clause; (ii) since the sampler is seeded and only timings vary,
   each noted count's (leaves, down-sets) over the 20 sweeps is logged once, which settles without flakiness
   whether a count of 0 down-sets is noted. Then Design 3: the tally block on directions {1, 1}; model.hpp
   `SlowCountTally`; R/bartcore.R `mergeSlowCountTallies`; tests/cpp a direct tally test; the R merge pinned in
   test-monotone.R.
4. Allocation message (monotone-count-alloc-message): model.hpp; tests/cpp in test_monotone.cpp and
   test_alloc.cpp; test-monotone.R's pin moved from "bad_alloc" to the new sentence. No NEWS (monotone
   constraints are new in 1.0-0).
5. Trials (binomial-trials-with-response-data): model.hpp, chain.hpp; tests/cpp in test_frequency.cpp. The
   Doxygen of `setData` states the contract the sampler keeps: trials non-null exactly where the response holds
   them.
6. Warm start (warm-start-undo-test): the switch in chain.hpp and tests/cpp/Makefile; test_alloc.cpp.
7. Fuzzer (mutation-fuzzer-completion-gap): test_fuzz.cpp; benchmarks/R/mutation-battery.R entry.

Records at landing: the ledger entry, this plan's Status and Landing note, the board items Done (seven built,
partial-update-missing-gauge closed as stale, b6-engine-robustness itself). The body of
monotone-slow-count-test-intermittent carries a paragraph that belongs to gp-kept-draw-kernel (dec-B237,
after 1.0-0), merged when the TODO moved to the board and on no item of its own: it moves to a new board item
before this one closes.

## Verification

Pins (tests/cpp unless named), each failing without its commit:

- Factor direction: `createSampler` with a direction on a subset-splitting column returns null, alone and
  beside a variance forest; with any direction and a linear or gp leaf covariate, null; an ordered factor's
  direction still builds the monotone leaf; each other factory returns null on any direction.
- Tally: the 20-sweep check on directions {1, 1} with all four clauses; `note(0.0, 3, 5)` on a fresh tally
  keeps 3 and 5; `add` of such a tally into an empty one keeps them; a strictly slower count still replaces
  them; R's merge of a tally that has noted none with one that has keeps the second's sizes.
- Allocation message: in test_alloc, `prepareLogNormalizerRatio` (then `logNormalizerRatio`) and
  `drawFromPriorForTree` each wrapped directly in `countAllocations` and `failsAt`, every failure point's
  `what()` the site's sentence, under both priors for the prior draw; `failNextCount` before
  `sampleNodeParametersFromPrior` gives the prior draw's sentence; test-monotone.R the same through R.
- Trials: a setData with new trials at the same and at a larger row count leaves the response's log-likelihood
  at given fits equal, bit for bit, to that of a sampler created on the new data; `testBinomialReadOffs`
  unchanged.
- Warm start: the equalities of Design 6 at every N, for the exception path and the `rebuildFailed` path.
- Fuzzer: completions with saved draws counted in the tally line and required nonzero at one seed.

Mutants (the reviewer runs each; each must fail a pin above, not only an older test):

1. `createSampler`'s refusal on a subset-splitting column removed. 2. `createSamplerOverStore`'s removed.
2b. `createSampler`'s refusal beside leaf covariates removed.
3. `note` reverted. 4. `add` reverted. 4b. `mergeSlowCountTallies` reverted.
5. The prior draw's conversion removed. 6. The move's conversion narrowed back to the ratio.
7. `LogisticResponse::setData` ignoring the trials argument.
8. `restoreTouched()` removed from the catch. 9. Removed from the `rebuildFailed` branch.
10. The saved-draw loop in `Chain::completeMissingDirections` skipped: the fuzz must fail on its own, with
    `testStateMissingRecord` disabled for the run.

Gates (engine tier, NEUTRAL): tests/cpp plain and under ASan and UBSan
(`ASAN_OPTIONS=detect_container_overflow=0`), with and without `BARTCORE_TEST_INSTALL_FAULT` where the
Makefile does not always set it; no local TSan (the tally is merged after the threads join, and CI's
cpp-tests TSan job runs the threaded suites); the full suite at default ncpu; once on the tip, the reference
build (`--preclean --configure-args=--enable-reference-build`) with the four reproducibility files and the trio
bitwise as in What moves, bisecting on a failure (commit 7, test-only, needs no trio of its own); lint_package, air, rc-codoc, win-drift, doc-freshness,
`mutation-battery.R verify-anchors`. No exact gates (nothing a fit carries changes). CI on the tip: every
per-push workflow (cpp-tests with its leak and TSan jobs), equivalence.yaml and sanitizers by dispatch.

## Size

About 125 engine lines (facade 30, model 45, chain 15, sampler 10, the switch 15, the wrappers' signatures
10), 15 bridge, 5 R, 400 tests/cpp (fuzzer 110, warm start 130, factories 60, trials 40, tally and message 60),
15 tinytest, 15 battery: about 575. Implementer about 8 agent-hours as estimated, 12 to 16 at the usual 1.5 to 2 times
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
5. The slow-count test runs its tally on directions {1, 1}, so every noted count has sizes the check accepts;
   the alternative, dropping the down-sets clause where `slowestLeaves == 2`, keeps a clause that holds only
   sometimes. The tie in `note`, `add` and R's merge is fixed as well, so the test does not depend on the clock
   even at 0-second counts; the alternative leaves the tie, cosmetic in a shipped run.
6. A compile-time switch defined only in tests/cpp for the `rebuildFailed` branch, firing after
   `rebuildLiveForest`; the alternatives were a runtime knob beside `TestStoreHooks` (a test path in shipped
   code that no R test arms) or covering only the exception path, leaving mutant 9 alive.
7. The conversions pinned by wrapping `prepareLogNormalizerRatio`, `logNormalizerRatio` and
   `drawFromPriorForTree` directly in test_alloc's counting and failing helpers, not through a whole sweep
   (which allocates outside counts) and not by a new knob in `buildMonotoneLeafOrder`.
8. No `-Werror` in tests/cpp; the alternative turns a new compiler's new warning into a red CI run unrelated to
   the change that meets it.
9. No bench-sampler run: no change on a path a sweep takes when nothing throws.
10. The gp-kept-draw-kernel paragraph moves to its own board item at landing.
11. The prior leaf draw's out-of-memory sentence, an agent call (wording is not taken to the maintainer):
    "out of memory counting a monotone tree's leaf order to draw its leaf values from the prior: the tree has
    too many leaves ordered by the constraint; a tree prior that grows smaller trees (a lower base or a higher
    power) avoids this, as do more trees in a fit." It names the remedy for `samplePriorPredictive()`, whose
    trees' size the tree prior alone sets, and for `$sampleLeafParametersFromPrior()` after a fit. The
    alternatives were the move's sentence (it names `prior = "joint"`, wrong here, since this draw counts under
    "joint" too) and the bare "std::bad_alloc".
12. One exception type with a site enum, not a second type; the alternative duplicates the type and every
    handler's view of it.
13. The bridge's stale comment and texts updated in this slice, though R cannot reach them; the alternative
    leaves texts that misname the cause for any other caller of the engine.
14. The trio and the snapshot files once on the tip, bisecting on a failure, and no local TSan; the
    alternative, a reference rebuild per commit, repeats work for NEUTRAL commits.

## Landing note

- The commits, in order: a3be9f6eb (tests/cpp warning-free), 3e96ab83f (factory refusals), 4eca458cc (the
  tally), 2971d8081 (the out-of-memory sentences), fc23ba9a1 (trials in the data call), 5120d42dc (the
  refused warm start), 0450e1caf (the fuzzer's kept-draw completion), 9177c0265 (doc freshness), a71f3027d
  (the fix round after review). No draw moves: the 70 fuzz digests match the base, the equivalence trio is
  bitwise identical (55, 19 and 11) and the four snapshot files pass on a reference build.
- The review ran 12 mutants plus its own and found no defect in package code. Two survived tests/cpp (the
  trials passed to `setDataInScale`, and `what()` ignoring the site); the fix round pinned both, and the one
  equivalent mutant (the move pair outside the try, which allocates nothing) led to a reworded comment.
- The review's finding 4 was answered by moving `createConstantLeafSampler` into `bartcore::detail`, its only
  caller being `createSampler`, rather than adding a refusal to it.
- The review noted, and the slice leaves, that `createSampler`'s monotone branch ignores `fp32Residual` (the
  bridge refuses that combination first), and that R's `a[["counts"]] == 0` merge branch is unreachable and
  kept only to match the engine.
- The board's gp-kept-draw-kernel paragraph moved to its own item (call 10). partial-update-missing-gauge
  closed as stale under dec-B321; engine-sd-install-repeat-check was already Done.
