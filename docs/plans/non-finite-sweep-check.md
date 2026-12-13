# non-finite-sweep-check: a sweep that leaves a value not finite stops the fit; a diverged k warns; unread test predictions are skipped

Status: PLANNED 2026-12-13 on k-infinite-draw 3074d6686 (PR 88, which lands first). One engine slice holding two
board items, non-finite-sweep-check (dec-B928, dec-B935) and callback-unread-test-predictions (dec-B790), as the
2026-12-12 close-out ordered. Three calls change what a user sees and are marked for the maintainer
([Calls for the maintainer](#calls-for-the-maintainer)); the rest are planner's calls with their alternatives.

agent: one opus implementer; one opus reviewer who runs the mutants under [Verification](#verification).
rng: NEUTRAL, bit for bit, every commit: the check, the flag and the skipped prediction draw nothing.
window: none; every surface touched is new in 1.0-0.
budget: about 130 lines of engine and bridge code (35 of them removed from the bridge), 50 of R, 10 of help,
400 of tests ([Cost](#cost)); `--preclean` on every install (a `SamplerBase` virtual is added).

## Goal

After every sweep, a chain whose fitted values, sigma, variance surface or k statistic are not finite stops the
run with an error naming the chain, the sweep, k and the likely cause; nothing is stored or handed to a callback
from that sweep. A run in which a chain ends a sweep with a forest's leaves all exactly 0 under a k prior of
infinite scale warns once per fit, naming the chains and the improper prior. Test rows are predicted only at a
draw whose test channel is stored or named, on bart()'s route and the flat C API's. No draw moves.

## Context

Every premise below was read on 3074d6686 in .claude/worktrees/nfsc-plan, or run against
scratch/libs/kinfr3-tip (shipped mode, built 2026-12-13 from the k-infinite-draw review tip). Probes are in
scratch/nfsc-plan/probes.

Rulings. dec-B928 (option (e); held in scratch/held-records-1212/): a per-sweep check, no threshold, read-only,
every family and leaf type, superseding k-infinite-draw's keep-k branch for a NaN statistic. dec-B926 and dec-B927:
chi(df, Inf) stays offered and a state may hold k = Inf, so infinity is not a failure. dec-B935: the divergence
warning. dec-B790: "dbarts computes the values stored plus the values named, and nothing else", which the board
item applies to test predictions (C26, scratch/close-out-2026-12-12/check/C26.md).

Evidence (scratch/kend-unwind/evidence.md, run by its planner on main 266829db1; read, not rerun):

- Nothing checks a value during a run; 0.9-34 checked nothing either (one `isnan`, on a latent draw), and its
  bart2 under chi(1.25, Inf) went silently to NaN near sweep 86,800 (referee, scratch/kend-referee/runs.txt).
- Non-finite routes on main: gp leaves at k = 0 (every fit NaN), linear leaves under logistic with
  chi(1.5, 1e-8) (20,000 of 20,000 fits NaN, k frozen by the NaN statistic). Fits that go NaN neither hang nor
  error in the gaussian, probit or logistic sweep; they run on.
- The gp and linear routes close when gp-leaf-k-zero and linear-leaf-large-offset land (dec-B928), so tests
  cannot rely on them ([Tests](#tests)).

Run by me (probes/p2-routes.R, kinfr3-tip): probit with an offset of 1e300, 5 trees, 40 sweeps: every fit finite
and k = 0 on every draw, no message. Inferred, not measured: to cancel the offset five trees carry leaves near
-2e299, whose squares overflow, so k's statistic is +Inf and its draw gives k = 0. Under this plan the fit stops at
the first sweep whose leaves are that large (the statistic check); dec-B928's rule covers it ("an input a double
cannot hold has no computable posterior and should be reported"). The builder's offset case confirms the
statistic is what fails. A gaussian weight of 1e308 on one row stayed finite. 0.9-34 (probes/p3-cran.R,
scratch/libs/cran) does the same on the offset route: bart2, probit, offset 1e300, chi(1.5, 2): every fit finite,
k = 0 on every draw, no message.

Run by me (probes/p1-errcall.R): an engine exception during a run reaches R today as
`Error in bartcoreSamplerRun(.self, numBurnIn, numSamples, callback) : <what()>` (the injected monotone count
failure). On the flat route the same text follows `dbarts_sampler_run: `
([`dbarts_sampler_run`](../../src/C_interface.cpp)). This plan uses that path unchanged.

Code (read):

- The sweep, [`Chain::runSweeps`](../../src/bartcore/chain.hpp): the forest loop
  ([`sampleParametersAndSetFits`](../../src/bartcore/chain.hpp) per tree, then
  [`finalizeTotalFits`](../../src/bartcore/chain.hpp) per forest), sigma, the combiner's glue, the variance
  forest ([`sweepVarianceForest`](../../src/bartcore/chain.hpp)), then the k draws
  ([`drawForestK`](../../src/bartcore/chain.hpp), [`drawSharedK`](../../src/bartcore/chain.hpp)) and DART,
  then [`storeSample`](../../src/bartcore/chain.hpp) and the draw callback. The warm-start sweeps,
  [`growForestFromRootSweeps`](../../src/bartcore/chain.hpp), repeat the body and also call drawForestK.
- k's statistic `kSumSquaredParams` is accumulated only for a forest whose k is drawn (`updateK`), and not at
  all by a monotone forest; [`ChiKHyperprior::update`](../../src/bartcore/model.hpp) keeps k at a NaN statistic
  (k-infinite-draw's keep-k branch) and at a zero statistic under an infinite scale (the July skip, dec-B927).
  Without the keep-k branch a NaN statistic would reach [`ChiKHyperprior::draw`](../../src/bartcore/model.hpp)
  and return +Inf silently.
- A chain's exception: on one thread it leaves [`Sampler::run`](../../src/bartcore/sampler.hpp) directly and the
  later chains do not start; on several, the first is kept, the others stop at their next sweep boundary, and it is
  rethrown after the join. `StoppedRunGuard` drops the saved-tree slots the run began. The bridge's
  [`captureExceptions`](../../src/R_interface_exceptions.hpp) turns it into an R error.
- Run-level reports already ride the run: the slow-count tally
  ([`slowCountTally`](../../src/bartcore/sampler.hpp), [`attachSlowCountTally`](../../src/R_interface_bartcore.cpp))
  is reset per run, attached as an attribute by [`bartcore_run`](../../src/R_interface_bartcore.cpp), warned by
  [`warnOnSlowCount`](../../R/bartcore.R) once per run() call, merged by
  [`runWithBurnIn`](../../R/bart.R) and [`bart2Negbin`](../../R/bart.R) so one fit warns once, and warned once per
  holder on the flat route ([`slowCountWarned`](../../src/R_interface_bartcore_common.hpp),
  [`raiseSlowCountWarning`](../../src/C_interface.cpp)).
- Test predictions: runSweeps passes `record` as sampleParametersAndSetFits's `updateTestFits` and zeroes and sums
  `totalTestFits` whenever `record` holds and test rows exist; the variance forest's test twin,
  [`refreshVarianceTestFits`](../../src/bartcore/chain.hpp), runs on the same condition. Only the copy in
  storeSample is gated on `results.testFits`. Under keepFits = FALSE, bartcore_run gives every per-observation
  channel scratch, so [`provideObserverScratch`](../../src/bartcore/sampler.hpp), which honors the callback's mask
  only for a channel left null, finds nothing to skip. The header already states the rule:
  [`dbarts_sampler_setDrawCallback`](../../inst/include/dbarts/dbarts.h) says a channel neither stored nor named
  "costs the run nothing". Audit for C26's flip condition: `totalTestFits` is read only by storeSample's test
  write and by the multinomial `combinedTestFits` that write calls; the prior draws and the variance refresh only
  write it. Nothing reads it outside a recorded draw, so (b) stands. Test prediction takes no generator.
- C26 timing (main ea0c019c5, arm64 macOS; read): 2000 rows, 10 predictors, 75 trees, 100 + 1000 sweeps, one
  chain, a callback naming "train": 0.38 s without test rows, 1.54 s with 2000; keepFits = FALSE, no callback:
  1.52 s against 0.37 s. Scripts copied to scratch/nfsc-plan/probes/c26.R and c26b.R.

## Design

### 1. The check: what, where, at what cost

One const member, `Chain::firstNonFinite()`, returns the first failing quantity in a fixed order (none, fitted
values, sigma, fitted variances, leaf values) and the forest it belongs to. It reads:

1. each forest's `totalFits` (n doubles each) and, for a coupling with amplitudes, the amplitudes;
2. sigma, where the chain draws it;
3. the variance surface `combinedVariance` (n doubles), under a variance forest;
4. k's statistic, where it is read: each forest that draws k alone, and a sharing group's standardized total,
   computed by one helper that drawSharedK also uses, so the two cannot differ.

runSweeps calls it once per sweep, burn-in included, after the variance forest and before the k draws, DART,
storeSample and the callback; on a failure it throws. Why there: it is the first point at which every quantity
the sweep draws is settled, k's statistic included, and the last before k reads that statistic or anything is
stored or shown to a callback. A failing sweep therefore stores nothing and reaches no callback, and update never
sees a NaN. growForestFromRootSweeps calls it at the same place, so the same holds for warm-start sweeps.

Cost: one branch-free pass over the fits per sweep (n doubles for a single forest, F times n for F forests, plus n
for a variance forest), an accumulate-and-test with no early exit, against the sweep's several passes per tree.
At 75 trees that is well under 1 percent of a sweep, at 10 trees about 1 percent; the timing gate measures it.
It reads the forests' own totals rather than `combinedFits()`, which for multinomial forms the softmax (an exp per
row and category) and for BCF a blend pass; a finite total and finite amplitudes give finite combined fits up to
overflow of the blend, and softmax is formed log-sum-exp safe.

No existing pass is shared. The passes that exist are [`finalizeTotalFits`](../../src/bartcore/chain.hpp), a
hand-unrolled kernel per forest, and the gaussian residual sum inside the family's sigma draw, which other
families lack. Folding the test into the first would put a reduction into a tuned loop and still leave the
amplitudes and the variance surface; folding it into the second covers one family. A separate pass keeps one site
for every family (planner's call 3).

What it does not check (outside dec-B928's words): the latents, ordinal thresholds, the negative-binomial shape
and a Student-t df. A NaN in any of them makes the fits non-finite on the next sweep, which the check stops. The
latent draws happen at the top of the next sweep, after this sweep's check, so a NaN fit never reaches them.

### 2. What replaces the keep-k branch

ChiKHyperprior::update loses its NaN branch. Its contract states that the statistic is a number, which both sweep
loops guarantee by checking before the k draws; an `assert` states it in debug builds. update keeps one keep
branch, the zero statistic under an infinite scale (dec-B927). testChiKHyperprior's "keeps k given a NaN sum of
squares" case is removed; the end-to-end case under [Tests](#tests) pins the replacement (a NaN statistic stops the
chain with k as the sweep found it).

Its comment no longer says k stays and the chain runs on. The engine-robustness plan's record
([bridge-01 and bridge-V-01: values no chain can run from are refused](review-2026-11-06/engine-robustness.md#bridge-01-and-bridge-v-01-values-no-chain-can-run-from-are-refused))
is not touched; it never stated the NaN rule.

### 3. The error, its route and the sampler left behind

The check throws a named exception type, `NonFiniteSweep` (deriving `std::runtime_error`), so tests/cpp catches it
by type. Its message is formed on the chain's own thread (snprintf, no R). Draft wording (dec-B920; the builder
may make it plainer, and the reviewer asks for that where it fits):

    the fit stopped at chain 2, sweep 912: the fitted values are no longer finite (k = 3.1e-09). A very large offset or a very small scale in k's prior can cause this.

- The quantity reads "the fitted values", "sigma", "the fitted variances", or, for k's statistic, "k cannot be
  drawn, because the leaf values are too large or are not numbers". The last covers both a NaN and a sum of squares
  past the largest double, as at an offset of 1e300.
- k is every forest's k in forest order ("k = 3.1e-09 and 0.52" for two). Under a fixed k the parenthesis reads
  "k = 1e-12, fixed" and the cause sentence ends "or a very small k can cause this".
- The cause sentence is fixed text. Picking one cause by looking at the offset's size or k's value would be a
  threshold, which dec-B928 rules out.
- The chain is counted from 1, as the callback's failure message counts it
  ([`FitCallbackRun`](../../src/R_interface_fitCallback.cpp)). The sweep is the chain's count of sweeps since the
  sampler was created or restored, so a bart() fit's kept-sample run, a negative-binomial fit's one-draw runs and
  stan4bart's sampling run all name the sweep of the fit. A warm-start sweep reads "grow sweep 3". This is a new
  counter on the chain, diagnostic only: it is not state, is not saved and moves no draw (call 7).

Route. The exception leaves runSweeps through `Chain::run`, which catches only cancels and allocation failures,
then Sampler::run (directly, or as `firstError` after the join), then the bridge. R route: bart(), bartc() through
it, and a dbartsSampler's run() raise the R error above, prefixed as every engine run error is. Flat route:
`dbarts_sampler_run: ` plus the same text. stan4bart's run wrapper (its R_UnwindProtect around dbarts_sampler_run)
clears its compiled results on the jump and the user sees that error; bartCause calls bart() and passes the error
on. Neither consumer changes.

State left behind. The throw comes after a completed partial scan: trees, leaves, fits, sigma, glue and the variance
forest hold this sweep's draws, every cache matches its trees, and k and the DART weights are as the sweep found
them. Nothing from the sweep is stored; `StoppedRunGuard` drops the saved-tree slots the run began, as for any
stopped run. Other chains stop at a sweep boundary (several threads) or never start (one thread). Nothing is rolled
back: that would need a copy of every chain each sweep. A later run starts from these values and in practice fails
again at its first sweep. getState returns them, and setState of such a state is refused by
[`drawnScalarsAreValid`](../../src/bartcore/chain.hpp) where sigma is not finite. Only the first chain's error is
reported when several fail.

### 4. The divergence warning

Engine. Each chain carries a flag, cleared by Sampler::run for every chain before any worker starts (where the
slow-count tally is reset) and set by drawForestK or drawSharedK when update takes its zero-statistic branch under
an infinite scale (the engine's own skip, dec-B935) with at least one leaf counted (`kNumLeaves > 0`). The flag is
written only by the thread that runs the chain and read only after the join, which orders the two; no atomic is
needed. The predicate is one ChiKHyperprior member that update and the chain both call, so the flag cannot drift
from the branch it reports. `kNumLeaves > 0` matters: a zero-tree forest, which `forest(n.trees = 0L)` makes, counts
no leaf and would otherwise flag on every sweep. A monotone forest and a fixed k never reach update and never flag.

A new SamplerBase virtual returns the flagged chains (`--preclean`). dbarts.h does not change, and neither does its
token.

Bridge and R, following the slow-count tally exactly:

- bartcore_run attaches `k.diverged` to its result (and to the burn-only carrier): the flagged chains counted from
  1 and the prior's df. [`bartcoreSamplerRun`](../../R/bartcore.R) calls a new `warnOnKDivergence` beside
  warnOnSlowCount; runWithBurnIn and bart2Negbin collect it across their runs (the union of chains) and warn once
  after the fit, as they do the tally. The sweep-closure entry `bartcore_runWithCallback`, which attaches no tally
  today, attaches nothing.
- dbarts_sampler_run raises it once per holder (a `kDivergenceWarned` flag placed after `slowCountWarned`; the flags
  stay last for the positional aggregate), evaluating the same R function, as raiseSlowCountWarning does.
- Class `c("dbartsKDivergenceWarning", "dbartsWarning")`. Draft wording:

      k grew without bound in chains 2 and 4, so their trees add nothing to the fit. k's prior, chi(1.5, Inf), is improper; give it a finite scale, such as chi(1.5, 2).

  With one chain, or every chain: "k grew without bound, so the trees add nothing to the fit." "Grew without bound"
  covers both a k at +Inf and one frozen near 1e153 with every leaf 0 (C30: three of five runs).

So bart(), bartBT and bartc warn once per fit, stan4bart once per fit (one holder), and a dbartsSampler driven run
by run warns at each run() call while the chain stays diverged, as the two sibling warnings do (call 13 asks the
maintainer).

The help sentence in man/dbartsPriors.Rd that says k "can drift to infinity" gains: "dbarts warns when it does."

### 5. Test predictions only when stored or named

Engine. runSweeps forms, once per sweep, `predictTest = record && numTestObservations > 0 && results.testFits !=
nullptr && testFitsAreDefined()`, and uses it where it now uses `record` for test work: the `totalTestFits` reset,
the argument to sampleParametersAndSetFits, and the `currTestFits` sum. The variance twin is gated on
`results.varianceTestFits != nullptr`. testFitsAreDefined is false for BCF, whose test channel storeSample fills
with NaN, so that prediction is skipped too. The prior-draw paths, which rebuild `totalTestFits` outside a run, are
unchanged.

Which channels count as stored or named:

| route | stored | named |
|---|---|---|
| bart(), keepFits = TRUE (the default without a callback) | test (and varianceTest) when test rows exist | callback.channels; NULL names all |
| bart(), keepFits = FALSE (bart's default with a callback) | none per observation | callback.channels only |
| dbartsSampler run() | as its control's keepFits | its callback.channels |
| flat C API | a non-null, present-by-size `results->test` | the mask given to dbarts_sampler_setDrawCallback |
| bartcore_runWithCallback | its caller's non-null "test" buffer | none |

Bridge. Under keepFits = FALSE, bartcore_run allocates no scratch: it leaves every per-observation channel null and
provideObserverScratch supplies the named ones, which it already does on the flat route. The scratch block, its
offsets and its zero strides go (about 35 lines). The flat route needs no change; the engine gate covers it.

keepFits = FALSE with test rows and no callback predicts nothing and returns nothing about the test rows. It does
not warn: keepFits documents that per-observation channels are not returned. This is the builder's call the board
item records; the help says it (below).

R and help. The varcount, the scalars, the glue, splitProbabilities and ordinal thresholds are stored by every fit
and stay filled. Help changes, wording the builder's:

- man/bart.Rd, callback.channels: the sentences
  ["Only the log-likelihood and the latent variables follow the names"](../../man/bart.Rd) to "always filled"
  become: the draw carries what the fit keeps and the channels named; with keepFits = FALSE (the default with a
  callback) a per-observation channel, test predictions above all, is computed only when named.
- man/dbartsControl.Rd, keepFits: ["allocates a per-chain one-draw SCRATCH buffer"](../../man/dbartsControl.Rd)
  becomes: keeps none of them; a callback gets the ones it names, and test rows are not predicted unless the
  callback names "test".

Variance. One header flag, DBARTS_DRAW_VARIANCE, names both halves (the R names "varianceFits" and
"varianceTestFits" map to it). Naming either computes both, as today (call 18).

Out of scope, reported (read, not run): rbart_vi predicts test rows at every Gibbs step, warmup included, and
drops them under keepTestFits = FALSE when there is no callback. It runs a dbartsSampler run(0, 1) per step with
keepFits = TRUE, so the fix here does not reach it. A follow-up item can pass the test rows only when kept or when
the callback reads them.

## Constraints

- Neutral: the equivalence trio bitwise and every snapshot file unchanged. No draw, stored value or saved state
  changes on a fit that does not fail. A fit that does fail on 3074d6686 returned values, and now errors
  (dec-B928).
- No threshold anywhere: every trigger is a value that is not finite, or the engine's own zero-statistic branch.
- A k of +Inf or 0 is never itself a trigger (dec-B926, dec-B927): a k = Inf chain under chi(df, Inf) runs on and
  warns. A k of 0 stops a fit only where its fits or statistic stop being finite (the gp leaf on the base).
- The engine stays R-agnostic: the message is formed in the engine without R; the warning text lives in R.
- dbarts.h and its token do not change. stan4bart and bartCause need no change (call 21 reports one bartCause
  observation).
- Out of scope: the gp and linear fixes (their own slices under dec-B928); refusing input; rbart_vi's test
  predictions; how engine run errors display their call (every one shows the internal call, probe p1).

## Steps

Commits by path, in this order; each builds and passes tests/cpp and the touched tinytest files.

1. Engine check. `NonFiniteSweep`, `Chain::firstNonFinite()`, the statistic helper shared with drawSharedK, the
   chain sweep counter, the calls in runSweeps and growForestFromRootSweeps, the message. ChiKHyperprior::update
   loses its NaN branch and gains the assert. Test hook (below). tests/cpp cases.
2. Divergence flag. The ChiKHyperprior predicate, the per-chain flag, its reset in Sampler::run, the SamplerBase
   virtual, the bridge attribute, the flat once-per-holder warning, `warnOnKDivergence`, the merges in
   runWithBurnIn and bart2Negbin, the dbartsPriors.Rd sentence, tests.
3. Test predictions. `predictTest` and the variance gate in runSweeps; bartcore_run's scratch removal; the two help
   passages; test-callback.R's channel pins and the new cases.
4. NEWS: one line under the 1.0-0 entry for the error and the warning. The test-prediction change touches no
   released surface (bart()'s callback is new in 1.0-0), so it gets no NEWS line.

Test hook (step 1). Every natural non-finite route but the offset one closes when the gp and linear slices land,
so the cases force the check's verdict. One unexported `.Call` test hook, process-wide, like the slow-count and
test-store hooks, arms "report quantity Q on chain c at its sweep s", one shot. The check reads it with one relaxed
atomic load per sweep and writes no state, so the sampler stays as the sweep left it. tests/cpp detection cases
write real non-finite values through the test peer instead (call 20).

## Tests

tests/cpp (a new file `test_sweep_check.cpp` beside test_sampler.cpp, with its own function names, added to the
Makefile's sources and to its clean recipe by name):

- Detection, through the test peer, on a chain after one sweep: a NaN and an Inf written into a forest's
  `totalFits` row, sigma, `combinedVariance`, an amplitude, and `kSumSquaredParams` with k drawn are each reported
  as their quantity and forest; with k fixed the statistic is not read. Instantiations: constant leaf (double and
  float residual), monotone, linear, gp; families gaussian, probit, logistic, aft, ordinal, nbinom; multinomial
  (K forests); BCF; heteroscedastic. A clean chain reports none.
- End to end with real values, at least two trees (one tree is redrawn from the response alone): a NaN written into
  one leaf and its fits; run(0, 1) throws NonFiniteSweep naming "fitted values", chain 1 and the sweep after the
  counter; k equals its value before the run; no draw stored; the draw callback not called for that sweep. The
  same at a burn-in sweep. Detection for a sharing group: two sharers whose statistics are each 1e308 and whose
  standardized sum overflows are reported as leaf values.
- The hook on chain 2 of two: on two threads chain 2's error is raised and chain 1 stops at a sweep boundary; on
  one thread chain 1 has finished and chain 2's error is raised. The hook keys on the same counter the message
  prints, so the counter is pinned by runs: the sweep number counts across two runs (run(0, 3) then a failure at
  the second run's sweep 2 reads "sweep 5").
- Divergence: chi(1.5, Inf) with chain 2's state at k = Inf (taken under any prior since dec-B927; the constant and
  gp leaves draw exactly 0 there, gp's pinned since 7c19846ce; the linear leaf's draw reads as exactly 0 through its
  infinite ridge, which the builder confirms on its base, since linear-leaf-large-offset replaces that draw):
  after run(0, 1) only chain 2 is flagged. Not flagged: a finite scale from the same state, fixed k = Inf, a
  monotone forest, a zero-tree forest under an infinite scale, a sharing group with one sharer's leaves nonzero.
  The flag clears at the next run once setModel gives a finite scale.
- Test predictions: test rows, `results.testFits` null, no callback: a NaN sentinel written into `totalTestFits` and
  `combinedVarianceTest` before the run is still there after it, and sigma, training fits and k are bitwise those of
  the same run storing test fits. A callback naming test with nothing stored gets test fits equal to the stored
  run's.

tinytest (a new `test-sweep-check.R`; edits to test-callback.R and test-capi.R; warnings counted with
withCallingHandlers):

- Through the hook, for each family (gaussian, probit, binomial logistic, aft, ordinal, nbinom, multinomial, a BCF
  formula fit, `variance = TRUE`) and each leaf type on gaussian (constant, monotone, linear, gp): bart() stops with
  an error naming "chain 1, sweep" and the quantity; the sigma case on gaussian and aft; the fitted-variances case
  on `variance = TRUE`; the leaf-values case wherever k is drawn. With n.chains = 2 and n.threads = 2, chain 2 is
  named. A bart() fit with n.burn = 5 and a callback counting its draws, the hook armed at sweep 8, stops after the
  callback has seen two draws, and the message names sweep 8.
- The natural route: probit with an offset of 1e300 stops at an early sweep with the leaf-values message (probe
  p2 shows it returns k = 0 silently on 3074d6686).
- After a forced error, a dbartsSampler disarms the hook and runs again without error, and getState succeeds.
- Flat route (test-capi.R's `capi_run`): the error begins "dbarts_sampler_run: the fit stopped at chain".
- Divergence: bart() with warm.start from a state holding k = Inf, under k = chi(1.5, Inf), warns exactly once
  across its burn and kept runs, class dbartsKDivergenceWarning, naming the chains. A dbartsSampler warns once per
  run() call. The flat route warns once over two runs on one holder. No warning under chi(1.5, 2) from the same
  state, under a fixed k = Inf, or under monotone().
- Test predictions: test-callback.R's "channels" block keeps its structure; under keepFits = FALSE the fields filled
  with no names drop train, test, the variance pair and forestFits, and each name adds its own. keepFits = FALSE
  with test rows and no callback raises no warning and returns no test element. The C26 identity: a callback naming
  "train" gives identical values with and without test rows.

## Verification

Builder, on arm64 macOS, libraries under scratch/libs/nfsc-*, logs naming the tip sha and library:

- tests/cpp: `cd tests/cpp && make && ./test_bartcore`, and the sanitizer build
  (`OPT="-O2 -g -fsanitize=address,undefined"`, `ASAN_OPTIONS=detect_container_overflow=0`), per
  [Gate hygiene](README.md#gate-hygiene).
- Full tinytest suite at default ncpu, one process, against a shipped install made with `--preclean`.
- Equivalence trio with `--bitwise` against the MANIFEST's current baselines on the reference build: the full
  per-scenario count of "identical draws (same RNG stream)" lines and no "max |z|" line.
- Snapshot files on the reference build (`--enable-reference-build`): every test-reproducibility file and
  test-rbart-reproducibility.R and test-xbart-reproducibility.R, unchanged.
- The cheap chain: `lintr::lint_package()` against the slice library, `air format --check .`,
  tools/check-rc-codoc.R, tools/check-win-drift.R, tools/check-doc-freshness.R, and
  `Rscript benchmarks/R/mutation-battery.R verify-anchors`, each on its own exit status.
- Consumers: stan4bart's and bartCause's tinytest suites against the slice library (both call paths this slice
  touches; no change expected).
- C26 reproduced (probes/c26.R and c26b.R, arm64 macOS, where C26 ran, shipped mode, median of 3). Pass: a callback
  naming "train" with 2000 test rows within 10 percent of the same fit without test rows (C26: 1.54 s against
  0.38 s); keepFits = FALSE with test rows and no callback within 10 percent of the fit without (1.52 s against
  0.37 s); naming "test" still about the old cost; callback values identical with and without test rows.

Timing of the check, on the x86 bench box (dbarts-x86), quiet, nothing else running:

- `Rscript benchmarks/R/bench-sampler.R record base.csv` on the base (main once k-infinite-draw has landed), then
  `compare base.csv` on the tip: exits 0 (no metric more than 5 percent slower).
- A targeted A/B for the check alone, alternating base and tip, 7 repetitions each, one chain, one thread, no test
  rows: gaussian n = 1e5 with 10 trees, and n = 1e4 with 75 trees, 200 sweeps each. Pass: the median tip/base
  ratio is at most 1.02 at 10 trees and at most 1.01 at 75. The bound at 10 trees is the expected 1 percent plus
  the box's run-to-run spread; a fail is rerun once before it is chased. Report both medians and the ratio.

Mutants for the reviewer (each must fail a named test; revert with `touch`):

1. firstNonFinite skips the forests' totals: the fitted-values cases fail.
2. The check runs only when `record` holds: the burn-in case fails.
3. The check moves after storeSample and the callback: the "no draw stored, callback not called" case fails.
4. update's NaN branch restored and the statistic left out of the check: the leaf-values and offset-1e300 cases
   fail.
5. The sweep counted within the run: the two-run "sweep 5" case and bart()'s two-draws case fail.
6. The chain named from 0: the chain-2 cases fail.
7. The divergence flag drops `kNumLeaves > 0`: the zero-tree case fails.
8. The flag is not cleared per run: the setModel case fails.
9. The flat route warns on every run: the two-runs-one-holder case fails.
10. runWithBurnIn does not merge: the once-per-fit count fails.
11. `predictTest` reverts to `record`: the `totalTestFits` sentinel case fails (and the C26 timing).
12. The variance twin is left ungated: the `combinedVarianceTest` sentinel fails.
13. bartcore_run keeps its keepFits = FALSE scratch: test-callback.R's channel pins fail.
14. firstNonFinite checks each sharer's statistic alone instead of the group's standardized sum: the overflowing-sum
    case fails.

## Cost

- Engine (chain.hpp, model.hpp, sampler.hpp, facade.hpp): about 95 lines added, 6 removed. Bridge
  (R_interface_bartcore.cpp, C_interface.cpp, the common header): about 30 added, 35 removed. R: about 50 (the
  warning, two merges, the hook's wrapper in inst/common if the tests share it). Help: about 10. Tests: about 250
  lines of tests/cpp and 150 of tinytest.
- One slice, engine tier ([Process by risk](README.md#process-by-risk)): this plan with a blind critique, one opus
  implementer (about 5 to 7 hours with gates), one opus review running the mutants (about 2 hours), the timing on
  the x86 box (about 30 minutes of box time). No exact gates: nothing a fit carries changes.

## Calls for the maintainer

Each changes what a user sees; the plan recommends and does not settle.

- Call 7, the sweep number. Recommended: the chain's count since the sampler was made or restored, so the number
  is the fit's sweep on every route. Alternatives: the count within the run, which reads "sweep 12" for the 512th
  sweep of a bart() fit and "sweep 1" on every negative-binomial failure; or a run argument giving the run's first
  sweep in the fit, plumbed through Sampler::run and both bridges, which still restarts on a dbartsSampler.
- Call 13, how often a hand-driven sampler warns. Recommended: once per run() call on the R route, as the
  Gaussian-process fallback and slow-count warnings do, once per fit through every front door, and once per holder
  on the flat route. Alternative: once per sampler on the R route too (a holder flag, like `scaleKeptWarned`); a
  Gibbs loop calling run(0, 1) then warns once, not at every step, but the R route stops reading as its two
  sibling warnings do.
- Call 5, the variance surface. Recommended: a non-finite fitted variance stops the fit, as "a fitted value" reads.
  Alternative: leave it out; the mean fits then go non-finite on the next sweep and stop there, after one draw
  with NaN variances is stored.

## Planner's calls

1. Placement: one check after the variance forest and before the k draws. Alternative: a check of each forest's
   totals right after its finalizeTotalFits, which stops before a later forest's draws read a NaN margin (a
   multinomial's interleaved Polya-Gamma draws), at the cost of a second site. The reviewer probes a multinomial
   fit with a NaN forest for a hang; a hang flips this.
2. The forests' totals and the amplitudes, not `combinedFits()`. Alternative: the combined fits, one array for
   every model, at a softmax per row for multinomial and a blend pass for BCF.
3. A separate pass. Alternative: fold into finalizeTotalFits or the gaussian sigma draw (see Design, 1).
4. k's statistic is checked only where it is read. Alternative: every forest's. A fixed-k forest gathers none.
5. See [Calls for the maintainer](#calls-for-the-maintainer).
6. Warm-start sweeps run the same check. Alternative: none there, leaving update a NaN case to define.
7. See [Calls for the maintainer](#calls-for-the-maintainer).
8. A named exception type. Alternative: a plain std::runtime_error, which tests can match only by text.
9. The cause sentence is fixed text that varies only between a drawn and a fixed k. Alternative: pick the cause
   from the offset's size or k's value, a threshold.
10. The failing chain is left as its sweep left it. Alternative: roll back to the sweep's start, which needs a copy
    of the chain per sweep.
11. update's NaN branch goes, with an assert. Alternative: keep it as a fallback; with the check before every
    caller it would be dead code.
12. The divergence flag is per run. Alternative: sticky for the chain's life, which would name a chain that a
    finite prior has since brought back.
13. See [Calls for the maintainer](#calls-for-the-maintainer).
14. `kNumLeaves > 0` in the divergence trigger. Alternative: the branch alone, which flags every zero-tree forest.
15. bartcore_runWithCallback attaches no divergence attribute, as it attaches no tally. Alternative: attach and
    warn there too.
16. The warning class name dbartsKDivergenceWarning, beside dbartsSlowCountWarning and dbartsGPFallbackWarning.
17. BCF's test prediction is skipped too (testFitsAreDefined). Alternative: gate on the pointer alone, predicting
    what storeSample then overwrites with NaN.
18. The variance flag keeps naming both halves. Alternative: gate varianceTest on the test flag as well, a change to
    what a flat caller naming only DBARTS_DRAW_VARIANCE receives.
19. Under keepFits = FALSE, train, the variance pair and forestFits follow the names as well as test (dec-B790's rule
    and C26's option (b)). Alternative: only test, keeping copies nobody reads.
20. A test hook that forces the check's verdict, with real values in tests/cpp. Alternative: natural routes only;
    every one but the offset route closes when the gp and linear slices land.
21. Reported, not acted on: bartCause's k search fits under chi(1, Inf) for a fifth of the run and takes
    `range(fit.init$k)`; a diverged initial fit now warns there, and its k range was already broken (Inf). Whether
    bartCause guards it is bartCause's question.
22. The error keeps the display every engine run error has (the internal call, probe p1). Alternative:
    `Rf_errorcall(R_NilValue, ...)` for run errors, a change to every engine error, outside this slice.
