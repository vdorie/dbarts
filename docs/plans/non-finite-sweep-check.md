# non-finite-sweep-check: a sweep that leaves a value not finite stops the fit; a diverged k warns; unread test predictions are skipped

Status: S2 FIXED 2026-12-15 after its review (LAND AFTER FIXES), BUILT and PLANNED the same day ([S2: reported values and rbart_vi's workers](#s2-reported-values-and-rbart_vis-workers)); LANDED 2026-12-13 (dec-A563; reviewed to LAND at 4278b5839); PLANNED 2026-12-13 on k-infinite-draw 3074d6686 (PR 88, which lands first); revised the same day from its
blind critique (scratch/nfsc-crit/report.md, [Critique and revision](#critique-and-revision)). One engine slice
holding two board items, non-finite-sweep-check (dec-B928, dec-B935) and callback-unread-test-predictions
(dec-B790), as the 2026-12-12 close-out ordered. Five calls change what a user sees; with the maintainer away they
are taken by recommendation and recorded for his ratification
([Calls taken for ratification](#calls-taken-for-ratification)). The rest are planner's calls with their
alternatives.

agent: one opus implementer; one opus reviewer who runs the mutants under [Verification](#verification).
rng: NEUTRAL, bit for bit, every commit: the check, the flag and the skipped prediction draw nothing.
window: none; every surface touched is new in 1.0-0.
budget: about 150 lines of engine and bridge code (35 of them removed from the bridge), 90 of R, 30 of help and
header comment, 480 of tests ([Cost](#cost)); `--preclean` on every install (a `SamplerBase` virtual is added).

## Goal

After every sweep, a chain whose fitted values, sigma, variance surface or k statistic are not finite stops the
run with a classed error, raised with the call the user made, naming the chain, the sweep, k and the likely cause;
nothing is stored or handed to a callback from that sweep. A sampler in which a chain ends a sweep with a forest's
leaves all exactly 0 under a k prior of infinite scale warns once, naming the chains and the improper prior. Test
rows are predicted only at a draw whose test channel is stored or named, on bart()'s route and the flat C API's.
No draw moves.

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
- Non-finite routes on main 266829db1: gp leaves at k = 0 (every fit NaN), linear leaves under logistic with
  chi(1.5, 1e-8) (20,000 of 20,000 fits NaN, k frozen by the NaN statistic). Fits that go NaN neither hang nor
  error in the gaussian, probit or logistic sweep; they run on.
- The gp route is already closed on the base: the gp leaf at k = 0 (dec-A548) landed before 3074d6686, and at k = 0
  the gp leaf gives finite fits under gaussian, probit and logistic (critique, probe c1, run by the critic on
  scratch/libs/nfsc-crit, built from 3074d6686). Round 1 of this plan said otherwise. The linear route closes when
  linear-leaf-large-offset lands.

Natural routes that survive both leaf fixes, one for every checked quantity (critique probes c3, c5, c7, c9, run by
the critic on 3074d6686; logs in scratch/nfsc-crit/logs; not rerun by me):

| quantity | route | on the base |
|---|---|---|
| fitted values | probit, offset 1.7e308 or -1.7e308 | every fit NaN, k stuck at 2 by the keep-k branch |
| sigma | gaussian, offset 1e300 | sigma +Inf on every draw (0.9-34 the same); setState refuses the state |
| variance surface | variance = TRUE, offset 1e300 | every fit NaN |
| k's statistic | probit or logistic, offset 1e154 and up | k = 0 and the statistic overflows on 50 of 50 draws |
| (already NaN) | nbinom, offset 1e300 | every fit NaN, k stuck at 2 |

Under the fixed order of the check (below), the variance route reports the fitted values first when both fail; its
message is pinned through the test hook.

Onset of the statistic route (critique c3, c6; probit and logistic, 5 trees, n = 100): at an offset of 1e150 k is
about 3e-150 and the statistic finite; from 1e154 to 1e305 k = 0 on every draw and the statistic overflows on 50 of
50 draws, with finite fits. 0.9-34 gives k = 0 and finite fits at 1e154 and 1e300 with no message. The fits there
carry nothing: their correlation with the offset-0 fit is about 0.4 from 1e5 to 1e150, 0.16 at 1e154 and 0 at
1e300 (c4). Fits that do not stop under this plan (c5): a fixed k of 1e-300 or 1e300, chi(1.5, 1e-160), y scaled by
1e300 or 1e-300, aft, Student-t, variance = TRUE with y scaled by 1e150 or 1e-150, and ordinal at offset 1e300 (its
k is not drawn, so its statistic is not read).

Run by me (probes/p2-routes.R, kinfr3-tip): probit with an offset of 1e300, 5 trees, 40 sweeps: every fit finite
and k = 0 on every draw, no message. The critic measured the cause (c3, c5): the leaves that cancel the offset
have squares that overflow, so k's statistic is +Inf and its draw gives k = 0. Under this plan the fit stops at the
first sweep whose leaves are that large (the statistic check, call A); dec-B928's rule covers it ("an input a
double cannot hold has no computable posterior and should be reported"). A gaussian weight of 1e308 on one row
stayed finite. 0.9-34 (probes/p3-cran.R, scratch/libs/cran) does the same on the offset route: bart2, probit,
offset 1e300, chi(1.5, 2): every fit finite, k = 0 on every draw, no message.

Run by me (probes/p1-errcall.R): an engine exception during a run reaches R today as
`Error in bartcoreSamplerRun(.self, numBurnIn, numSamples, callback) : <what()>` (the injected monotone count
failure). On the flat route the same text follows `dbarts_sampler_run: `
([`dbarts_sampler_run`](../../src/C_interface.cpp)). Both are internal names; the check's error does not take
that path ([3. The error, its route and the sampler left behind](#3-the-error-its-route-and-the-sampler-left-behind)).

Code (read):

- The sweep, [`Chain::runSweeps`](../../src/bartcore/chain.hpp): the forest loop
  ([`sampleParametersAndSetFits`](../../src/bartcore/chain.hpp) per tree, then
  [`finalizeTotalFits`](../../src/bartcore/chain.hpp) per forest), sigma, the combiner's glue, the variance
  forest ([`sweepVarianceForest`](../../src/bartcore/chain.hpp)), then the k draws
  ([`drawForestK`](../../src/bartcore/chain.hpp), and before this slice a separate `drawSharedK`) and DART,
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
latent draws happen at the top of the next sweep, after this sweep's check, so a NaN fit never reaches them. No
probed route hangs before the check (critique c2, c9: a multinomial at a category offset of 1.7e308, monotone,
linear, a variance forest and two forests with NaN values each finish in 0.1 s; the Polya-Gamma draw returns NaN
for a non-finite argument).

Known gaps, stated rather than closed:

- A value that overflows only when reported escapes: a finite total plus a finite offset past the largest double,
  or a BCF blend whose amplitude times a finite total overflows. Closing them means checking `combinedFits()` and
  the offset sum, the softmax and blend passes the check avoids (planner's call 2). Both need values within a
  factor of a few of 1e308.
- With two chains failing on separate threads in one run, which one the error names depends on timing (the first
  to throw). Tests use one failing chain.
- After a failure, setState of the failed chain's state is refused with the existing "state is not consistent
  with this sampler" (critique c7). That message is the state check's own, outside this slice; a follow-up can
  make it say which value it refuses.
- A later run's first sweep reads the failed state (its latent draws, a sweep hook) before its own check fires.
  It runs, and stops at its first sweep.

### 2. What replaces the keep-k branch

ChiKHyperprior::update loses its NaN branch. Its contract states that the statistic is a number, which both sweep
loops guarantee by checking before the k draws; an `assert` states it in debug builds. Its only callers are
drawForestK and drawSharedK, both inside the two sweep loops (critique, read). An infinite statistic stops the fit
too (call A, [Calls taken for ratification](#calls-taken-for-ratification)); update's draw at +Inf, k = 0, is never
reached from a sweep. update keeps one keep
branch, the zero statistic under an infinite scale (dec-B927). testChiKHyperprior's "keeps k given a NaN sum of
squares" case is removed; the end-to-end case under [Tests](#tests) pins the replacement (a NaN statistic stops the
chain with k as the sweep found it).

Its comment no longer says k stays and the chain runs on. The engine-robustness plan's record
([bridge-01 and bridge-V-01: values no chain can run from are refused](review-2026-11-06/engine-robustness.md#bridge-01-and-bridge-v-01-values-no-chain-can-run-from-are-refused))
is not touched; it never stated the NaN rule.

### 3. The error, its route and the sampler left behind

The check throws a named exception type, `NonFiniteSweep` (deriving `std::runtime_error`), so tests/cpp catches it
by type. It carries the chain, the sweep, whether the sweep is a grow sweep and the quantity as plain fields beside
its message, which is formed on the chain's own thread (snprintf, no R). Draft wording (dec-B920; the builder
may make it plainer, and the reviewer asks for that where it fits):

    the fit stopped at chain 2, sweep 912: the fitted values are no longer finite (k = 3.1e-09). A very large response or offset, or a very small k (or a very small scale in k's prior), can cause this.

- The quantity reads "the fitted values", "sigma", "the fitted variances", or, for k's statistic, "k cannot be
  drawn, because the leaf values are too large or are not numbers". The last covers both a NaN and a sum of squares
  past the largest double, as at an offset of 1e300.
- k is every forest's k in forest order ("k = 3.1e-09 and 0.52" for two). Under a fixed k the parenthesis reads
  "k = 1e-12, fixed". S1 ended the cause sentence by the prior ("A very large offset or a very small scale in k's
  prior" drawn, "or a very small k" fixed); S2 made it one sentence naming the response too (call S2-5).
- The cause sentence is fixed text. Picking one cause by looking at the offset's size or k's value would be a
  threshold, which dec-B928 rules out.
- The chain is counted from 1, as the callback's failure message counts it
  ([`FitCallbackRun`](../../src/R_interface_fitCallback.cpp)). The sweep is the chain's count of sampling sweeps,
  burn-in included, since the sampler was created or restored, so a bart() fit's kept-sample run, a
  negative-binomial fit's one-draw runs and stan4bart's sampling run all name the sweep of the fit. Restored means
  setState (the counter returns to 0) or a warm start (bart()'s warm.start builds a new sampler, so its counter starts
  at 0). This is a new counter on the chain, diagnostic only: it is not state, is not saved and moves no draw
  (call 7).
- Grow-from-root sweeps (bart()'s n.grow.sweeps, a sampler's growFromRoot()) have their own count, from 1 within
  each growFromRoot call, and read "grow sweep 2". They do not advance the sampling count, so a fit grown for three
  sweeps whose first sampling sweep fails reads "sweep 1" (call 7).

Route in the engine. The exception leaves runSweeps through `Chain::run`, which catches only cancels and
allocation failures, then Sampler::run (directly, or as `firstError` after the join), then the bridge. From a grow
sweep it leaves growForestFromRootSweeps through growForestFromRoot, whose catch-all calls
`settleAfterAllocationFailure` and rethrows, then Sampler::growFromRoot (inline, or `firstError` after its join).
settleAfterAllocationFailure acts only on a tree in flight, and the check runs after the tree loop, where none is
(read; the builder confirms it and the grow test below pins that the grown trees survive).

The R condition (call B, [Calls taken for ratification](#calls-taken-for-ratification)). The error a user meets is
an R condition of class `c("dbartsNonFiniteSweepError", "error", "condition")` (the shape of
`dbartsMatrixResponseError`), carrying `chain`, `sweep`, `grow` and `quantity` fields, and raised with the call of
the function the user called. It does not take the path every other engine error takes today, which displays
`Error in bartcoreSamplerRun(.self, numBurnIn, numSamples, callback)` (probe p1):

- Bridge. [`captureExceptions`](../../src/R_interface_exceptions.hpp) catches `NonFiniteSweep` before
  `std::exception` and marks the CapturedError with its kind and fields. bartcore_run and bartcore_growFromRoot,
  on that kind and only after their unwind and cleanup as now, return a small carrier (an empty list with a
  `nonfinite.sweep` attribute: message, chain, sweep, grow, quantity) in place of calling Rf_error. Every other
  error keeps its Rf_error. bartcore_runWithCallback, which has no R caller, keeps a plain Rf_error.
- R. One function, `stopNonFiniteSweep(info, call)`, builds and raises the condition. bartcoreSamplerRun and
  bartcoreRun call it on the carrier with no call; a dbartsSampler's run() and growFromRoot() methods pass their own
  `sys.call()`, as the user wrote it. Each front door that drives a sampler itself, bart() (its `suppliedCall`),
  bartBT, xbart and rbart_vi, wraps its runs in one helper, `withFitCall(expr, call)`, a calling handler that
  re-raises the condition with its own call. A calling handler keeps the frames for traceback() and recover; the
  outermost front door's call is the one shown. So `bart(y ~ x, offset = o)` shows `Error in bart(y ~ x, offset =
  o) :`, rbart_vi's Gibbs steps show rbart_vi's call, and `sampler$run(0, 10)` shows that. bartc shows the
  bart() call bartCause makes; bartCause can rewrap by class.
- Flat route. dbarts_sampler_run, on the same kind, raises the same classed condition by evaluating
  stopNonFiniteSweep in dbarts's namespace with no call, as raiseSlowCountWarning evaluates warnOnSlowCount, and
  without the `dbarts_sampler_run: ` prefix, an internal name dec-B920 keeps out of text a user sees. The entry
  holds nothing of the library's when it raises, as now. stan4bart's run wrapper (its R_UnwindProtect around
  dbarts_sampler_run) clears its compiled results on the jump, and its user sees `Error: the fit stopped at chain
  ...`; stan4bart can catch the class. Every other flat-route error keeps its prefix.

What else this touches: R_interface_exceptions.hpp (one catch arm and a kind field), the three bridge raise sites,
about 25 lines of R (the two functions, the four wrapping front doors and the two methods' calls), dbarts.h's
comment (below), and NEWS. No exported function's signature changes. The display of every other engine error is
unchanged and stays outside this slice.

dbarts.h. The `dbarts_sampler_run` block, which lists every warning a run raises and the state each error leaves,
gains two paragraphs, comment only: a sweep that leaves a chain's fitted values, sigma, fitted variances or k's
statistic not finite raises an R error of class dbartsNonFiniteSweepError, without a call, once every chain has
joined; the results of the call are discarded and its saved trees dropped as a stop drops them; each chain holds
what its last sweep drew, with k and the DART weights as that sweep found them, and the handle stays valid; a
later run starts from there. And the divergence warning (section 4): when, how often, what re-arms it, and that a
handler exiting on it leaves complete results and a consistent sampler, as the slow-count paragraph says. The
token, DBARTS_C_API_HASH, folds signatures, enums, statuses and struct layouts and no comment (read, the header's
own account), so it does not move; the builder confirms that dbarts compiles with the token as baked and that
tools/check-api-hash.sh passes.

State left behind. The throw comes after a completed partial scan: trees, leaves, fits, sigma, glue and the variance
forest hold this sweep's draws, every cache matches its trees, and k and the DART weights are as the sweep found
them. Nothing from the sweep is stored; `StoppedRunGuard` drops the saved-tree slots the run began, as for any
stopped run. Other chains stop at a sweep boundary (several threads) or never start (one thread). Nothing is rolled
back: that would need a copy of every chain each sweep. A later run starts from these values and in practice fails
again at its first sweep. getState returns them, and setState of such a state is refused by
[`drawnScalarsAreValid`](../../src/bartcore/chain.hpp) where sigma is not finite. Only the first chain's error is
reported when several fail; on several threads which one is first depends on timing. A grow-sweep failure leaves
the trees as grown up to that sweep.

### 4. The divergence warning

Engine. Each chain carries a flag, cleared by Sampler::run for every chain before any worker starts (where the
slow-count tally is reset) and set by drawForestK or drawSharedK when update takes its zero-statistic branch under
an infinite scale (the engine's own skip, dec-B935) with at least one leaf counted (`kNumLeaves > 0`). The flag is
written only by the thread that runs the chain and read only after the join, which orders the two; no atomic is
needed. The predicate is one ChiKHyperprior member that update and the chain both call, so the flag cannot drift
from the branch it reports. `kNumLeaves > 0` matters: a zero-tree forest, which `forest(n.trees = 0L)` makes, counts
no leaf and would otherwise flag on every sweep. A monotone forest and a fixed k never reach update and never flag.

A new SamplerBase virtual returns the flagged chains (`--preclean`). dbarts.h's signatures do not change, and
neither does its token; its run block gains the comment above. Grow sweeps may set the flag; Sampler::run clears it
before its own sweeps, so grow sweeps never warn (their k under an infinite scale is the first sampling sweep's
concern).

Once per sampler (call 13, [Calls taken for ratification](#calls-taken-for-ratification)). The holder carries one
flag, `kDivergenceWarned`, placed after `slowCountWarned` (the flags stay last for the positional aggregate) and
read by both routes, since they share the holder:

- R route. bartcore_run attaches `k.diverged` (the flagged chains counted from 1 and the prior's df) to its result,
  and to the burn-only carrier, only while the flag is clear, and sets the flag when it does.
  [`bartcoreSamplerRun`](../../R/bartcore.R) calls a new `warnOnKDivergence` beside warnOnSlowCount.
  runWithBurnIn and bart2Negbin collect it across their runs and warn once after the fit, as they do the tally; the
  burn run's report is muffled and carried, not lost. The sweep-closure entry `bartcore_runWithCallback`, which
  attaches no tally today, attaches nothing.
- Flat route. dbarts_sampler_run raises it under the same flag, evaluating the same R function, as
  raiseSlowCountWarning does.
- Re-arming. The engine keeps a count of writes that changed a forest's k prior (its df, its scale, or drawn against
  fixed), bumped only by a write that differs from the prior in force; the holder records the count when it warns
  and warns again once the count has moved. So setModel and setLeafPrior (and setForest where it reaches k's prior)
  re-arm it, a write equal to the prior in force does not, and the builder need not list the entries by hand. A
  sampler re-created from a stored state is a new holder and may warn once more, as the slow-count warning may.
  setState carries no model and does not re-arm.
- The warning names the chains of the run that first flags; a chain that diverges in a later run on the same
  sampler is not named again. Under the improper prior a diverged chain stays diverged (critique c8: rbart_vi with
  chi(1.5, Inf) held k at 7.11e153 on every kept draw over 3000 steps), so the repeats would carry no news.
- Class `c("dbartsKDivergenceWarning", "dbartsWarning")`. Draft wording:

      k grew without bound in chains 2 and 4, so their trees add nothing to the fit. k's prior, chi(1.5, Inf), is improper; give it a finite scale, such as chi(1.5, 2).

  With one chain, or every chain: "k grew without bound, so the trees add nothing to the fit." "Grew without bound"
  covers both a k at +Inf and one frozen near 1e153 with every leaf 0 (C30: three of five runs).

So bart(), bartBT and stan4bart warn once per fit, xbart once per sampler it builds, rbart_vi and a hand-driven
dbartsSampler once per sampler (not at every run(0, 1) step), and a fit made of several samplers once per sampler:
a hurdle fit once per component, bartc once per bart() it makes.

The help sentence in man/dbartsPriors.Rd that says k "can drift to infinity" gains: "dbarts warns once when it
does." man/dbartsSampler-class.Rd's run item gains one sentence: the warning comes once per sampler, and again after
a change to k's prior.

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

The result list keeps naming its "variance" slot (value NULL) whenever the model carries the channel, as it does
today under keepFits = FALSE. bart() tells a heteroscedastic fit by `"variance" %in% names(samples)`
(R/bart.R, the `hasVariance` line), and predict's posterior-predictive guard reads the descriptor
that sets; the scratch removal must not drop the name with the buffer. A test and a mutant pin it.

keepFits = FALSE with test rows and no callback predicts nothing and returns nothing about the test rows. It does
not warn: keepFits documents that per-observation channels are not returned. This is the builder's call the board
item records; the help says it (below).

R and help. The varcount, the scalars, the glue, splitProbabilities and ordinal thresholds are stored by every fit
and stay filled. Help changes, wording the builder's:

- man/bart.Rd, callback.channels: the sentences
  "Only the log-likelihood and the latent variables follow the names" to "always filled" (the text at base)
  become: the draw carries what the fit keeps and the channels named; with keepFits = FALSE (the default with a
  callback) a per-observation channel, test predictions above all, is computed only when named.
- man/dbartsControl.Rd, keepFits: "allocates a per-chain one-draw SCRATCH buffer" (the text at base)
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
  (dec-B928), from an offset of about 1e154 on a probit or logistic fit (call A).
- No threshold anywhere: every trigger is a value that is not finite, or the engine's own zero-statistic branch.
- A k of +Inf or 0 is never itself a trigger (dec-B926, dec-B927): a k = Inf chain under chi(df, Inf) runs on and
  warns. A k of 0 stops a fit only where its fits or statistic stop being finite; at k = 0 on the base the gp leaf's
  fits are finite (critique c1), and the k = 0 that an offset of 1e154 or more gives comes from an overflowed
  statistic, which stops.
- The engine stays R-agnostic: the message is formed in the engine without R; the warning text lives in R.
- dbarts.h changes in comment only and its token does not move. stan4bart and bartCause need no change (call 21
  reports one bartCause observation); both may catch the new class.
- Out of scope: the linear fix (its own slice under dec-B928); refusing input; rbart_vi's test predictions; how
  every other engine run error displays its call (each shows the internal call, probe p1); setState's wording when
  it refuses a failed state.

## Steps

Commits by path, in this order; each builds and passes tests/cpp and the touched tinytest files.

1. Engine check. `NonFiniteSweep` with its fields, `Chain::firstNonFinite()`, the statistic helper shared with
   drawSharedK, the sampling and grow sweep counters (reset by setState), the calls in runSweeps and
   growForestFromRootSweeps, the message. ChiKHyperprior::update loses its NaN branch and gains the assert. Test
   hook (below). tests/cpp cases.
2. The condition. captureExceptions' arm, the carrier in bartcore_run and bartcore_growFromRoot, the flat route's
   classed raise, `stopNonFiniteSweep`, `withFitCall` at the front doors, dbarts.h's comment on the error,
   test-sweep-check.R's route cases.
3. Divergence flag. The ChiKHyperprior predicate, the per-chain flag, its reset in Sampler::run, the SamplerBase
   virtual, the k-prior write count, the holder flag on both routes, `warnOnKDivergence`, the merges in
   runWithBurnIn and bart2Negbin, dbarts.h's comment on the warning, the two help sentences, tests.
4. Test predictions. `predictTest` and the variance gate in runSweeps; bartcore_run's scratch removal keeping the
   "variance" name; the two help passages; test-callback.R's channel pins and the new cases.
5. NEWS, under the 1.0-0 entry: the error, naming the change from 0.9-34 (a probit or logistic fit with an offset
   of about 1e154 or more, or a gaussian fit whose sigma overflows, used to return k = 0 or an infinite sigma
   silently and now stops with an error), and the warning. The test-prediction change touches no released surface
   (bart()'s callback is new in 1.0-0), so it gets no NEWS line.

Test hook (step 1). Natural routes exist for every quantity (Context), and the end-to-end cases use them; the hook
places a failure at a chosen chain and sweep, which no natural route can. One unexported `.Call` test hook,
process-wide, like the slow-count and test-store hooks, arms "report quantity Q on chain c at its sweep s" (or grow
sweep s), one shot. The check reads it with one relaxed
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
  the second run's sweep 2 reads "sweep 5"); after setState the count restarts (a failure at the next run's second
  sweep reads "sweep 2").
- Grow sweeps: a NaN written through the test peer into one row of the response before growFromRoot(3) throws
  NonFiniteSweep with grow set and sweep 1 (grow rebuilds every tree, so a NaN written into the fits alone would be
  overwritten); the hook at grow sweep 2 throws "grow sweep 2", and the trees afterwards are the ones grown (not single
  leaves: settleAfterAllocationFailure left nothing to settle). growFromRoot(3) then a run whose second sweep fails
  reads "sweep 2". A multi-forest grow (two forests) reports the forest. A clean grow throws nothing.
- Divergence: chi(1.5, Inf) with chain 2's state at k = Inf (taken under any prior since dec-B927; the constant and
  gp leaves draw exactly 0 there, gp's pinned since 7c19846ce; the linear leaf's draw reads as exactly 0 through its
  infinite ridge, which the builder confirms on its base, since linear-leaf-large-offset replaces that draw):
  after run(0, 1) only chain 2 is flagged. Not flagged: a finite scale from the same state, fixed k = Inf, a
  monotone forest, a zero-tree forest under an infinite scale, a sharing group with one sharer's leaves nonzero.
  The flag clears at the next run once setModel gives a finite scale.
- Test predictions, for each leaf type (constant, monotone, linear, gp) and for a variance forest: test rows,
  `results.testFits` null, no callback: a NaN sentinel written into `totalTestFits` (and `combinedVarianceTest`)
  before the run is still there after it, and sigma, training fits, k and the trees are bitwise those of the same
  run storing test fits. A callback naming test with nothing stored gets test fits equal to the stored run's.

tinytest (a new `test-sweep-check.R`; edits to test-callback.R and test-capi.R; warnings counted with
withCallingHandlers):

- Natural routes, no hook (Context's table; small n, 5 trees, a few sweeps; the sweep is not pinned): bart() with
  probit and an offset of 1.7e308 stops with the fitted-values message; gaussian with an offset of 1e300 with the
  sigma message; probit and logistic with an offset of 1e154, and of 1e300, with the leaf-values message;
  `variance = TRUE` with an offset of 1e300 stops (class only, since the fitted values fail first); probit with
  n.grow.sweeps = 2 and an offset of 1.7e308 stops at a grow sweep (not measured: the builder confirms on the base
  that the grown fits are NaN; if not, the hook carries this case). Each error has class dbartsNonFiniteSweepError
  and `conditionCall` equal to the bart() call as written. Not stopping, as on the base (critique c3, c5): probit at
  an offset of 1e150, a fixed k of 1e-300, chi(1.5, 1e-160), y times 1e300, and ordinal at an offset of 1e300 each
  run to the end.
- Through the hook, for each family (gaussian, probit, binomial logistic, aft, ordinal, nbinom, multinomial, a BCF
  formula fit, `variance = TRUE`) and each leaf type on gaussian (constant, monotone, linear, gp): bart() stops with
  an error naming "chain 1, sweep" and the quantity; the sigma case on gaussian and aft; the fitted-variances case
  on `variance = TRUE`; the leaf-values case wherever k is drawn. With n.chains = 2 and n.threads = 2, chain 2 is
  named. A bart() fit with n.burn = 5 and a callback counting its draws, the hook armed at sweep 8, stops after the
  callback has seen two draws, and the message names sweep 8.
- The call shown: a dbartsSampler's run() error has `conditionCall` equal to the `sampler$run(...)` call; one from
  growFromRoot() its call; xbart and rbart_vi (hook armed) their own calls; none is bartcoreSamplerRun.
- After a forced error, a dbartsSampler disarms the hook and runs again without error, and getState succeeds.
- Flat route (test-capi.R's `capi_run`): the error has class dbartsNonFiniteSweepError, no call, and a message that
  begins "the fit stopped at chain" with no "dbarts_sampler_run" in it.
- Divergence: bart() with warm.start from a state holding k = Inf, under k = chi(1.5, Inf), warns exactly once
  across its burn and kept runs, class dbartsKDivergenceWarning, naming the chains. A dbartsSampler warns once over
  three run() calls; after setModel or setLeafPrior gives k a different prior and back to chi(1.5, Inf), it warns
  once more; after a setLeafPrior equal to the prior in force, it does not. rbart_vi with chi(1.5, Inf), one tree
  and no signal (critique c8's case, short) warns once. The flat route warns once over two runs on one holder. No
  warning under chi(1.5, 2) from the same state, under a fixed k = Inf, or under monotone().
- Test predictions: test-callback.R's "channels" block keeps its structure; under keepFits = FALSE the fields filled
  with no names drop train, test, the variance pair and forestFits, and each name adds its own. keepFits = FALSE
  with test rows and no callback raises no warning and returns no test element. The C26 identity, for a constant,
  a linear and a gp leaf: a callback naming "train" gives identical values with and without test rows.
- The "variance" slot: a `variance = TRUE` fit under keepFits = FALSE (a callback naming only "train") still reads
  as heteroscedastic, and `predict(type = "ppd")` on it behaves as it does on 3074d6686 (the builder records which
  on the base first); a homoscedastic fit under keepFits = FALSE reads as homoscedastic.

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
  `Rscript benchmarks/R/mutation-battery.R verify-anchors`, each on its own exit status. dbarts.h's token: dbarts
  compiles against the baked DBARTS_C_API_HASH (its static_assert) and `sh tools/check-api-hash.sh` exits 0.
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
4. update's NaN branch restored and the statistic left out of the check: the leaf-values and natural offset cases
   fail.
5. The sweep counted within the run: the two-run "sweep 5" case and bart()'s two-draws case fail. (5b) setState
   leaves the counter: the "sweep 2 after setState" case fails. (5c) grow sweeps advance the sampling counter: the
   "growFromRoot(3) then sweep 2" case fails.
6. The chain named from 0: the chain-2 cases fail.
7. The divergence flag drops `kNumLeaves > 0`: the zero-tree case fails.
8. The engine flag is not cleared per run: the tests/cpp case in which the flag clears once setModel gives a finite
   scale fails.
9. The holder flag is ignored (the bridge attaches every run, and the flat route warns every run): the
   three-runs and two-runs-one-holder cases fail.
10. runWithBurnIn drops the burn run's report instead of carrying it: bart()'s warm-start case, which diverges in
    the burn run, does not warn.
11. `predictTest` reverts to `record`: the `totalTestFits` sentinel case fails (and the C26 timing).
12. The variance twin is left ungated: the `combinedVarianceTest` sentinel fails.
13. bartcore_run keeps its keepFits = FALSE scratch: test-callback.R's channel pins fail.
14. firstNonFinite checks each sharer's statistic alone instead of the group's standardized sum: the overflowing-sum
    case fails.
15. growForestFromRootSweeps runs no check: the tests/cpp grow cases and the natural grow case fail.
16. Sigma left out of firstNonFinite: the tests/cpp sigma case and the natural gaussian-offset case fail.
17. The variance surface left out of firstNonFinite: the tests/cpp `combinedVariance` case and the hook's
    fitted-variances case fail.
18. bartcore_run drops the "variance" name under keepFits = FALSE: the heteroscedastic keepFits = FALSE case fails.
19. The front doors do not wrap (no `withFitCall`): bart()'s `conditionCall` cases fail.
20. The carrier is replaced by Rf_error: every class check fails.
21. The k-prior write count is not bumped (no re-arm): the setModel and setLeafPrior re-arm case fails; bumped on
    an equal write: the equal-setLeafPrior case fails.
22. The flat route keeps its "dbarts_sampler_run: " prefix: test-capi.R's message case fails.

## Cost

- Engine (chain.hpp, model.hpp, sampler.hpp, facade.hpp): about 110 lines added, 6 removed (the round-1 95, plus
  the exception's fields, the grow counter and the k-prior write count). Bridge (R_interface_bartcore.cpp,
  C_interface.cpp, R_interface_exceptions.hpp, the common header): about 40 added, 35 removed. R: about 90 (the
  warning, two merges, `stopNonFiniteSweep`, `withFitCall` and its sites, the hook's wrapper). Help and header
  comment: about 30 (dbarts.h about 15, NEWS, three Rd passages). Tests: about 290 lines of tests/cpp (grow cases,
  leaf types in the sentinel) and 190 of tinytest (the natural routes about 40, calls and re-arming about 20).
- One slice, engine tier ([Process by risk](README.md#process-by-risk)): this plan, critiqued and revised, one opus
  implementer (about 6 to 8 hours with gates), one opus review running 22 mutants (about 2.5 hours), the timing on
  the x86 box (about 30 minutes of box time). No exact gates: nothing a fit carries changes.

## Calls taken for ratification

Each changes what a user sees. The maintainer is away; each is taken by recommendation (the critique's and the
planner's agreeing) and recorded for his ratification. The plan is built as written here.

- Call A, an overflowing k statistic stops the fit (critique finding 1). Taken: stop. From an offset of about 1e154
  on a probit or logistic fit (measured onset, critique c3: finite statistic at 1e150, overflow on every draw from
  1e154 to 1e305), the leaves' sum of squares passes the largest double, k's draw gives 0, and the fit stops. 0.9-34
  and the base return k = 0 and finite fits there with no message; those fits carry nothing (correlation with the
  offset-0 fit 0.16 at 1e154, 0 at 1e300, critique c4), and k = 0 is not the posterior's k. NEWS names the change
  from 0.9-34. Alternative: treat an infinite statistic as k's limit (k = 0, today's behavior) and check only NaN;
  the cost is that those fits keep returning meaningless values silently. dec-B928's evidence listed these fits as
  "finite, k = 0", so the ruling did not see that they would stop.
- Call B, the condition and its call (critique finding 8; round 1's planner's call 22). Taken: a classed R error,
  dbartsNonFiniteSweepError, raised with the call of the function the user called (bart(), bartBT, xbart,
  rbart_vi, a sampler's run() or growFromRoot()), and on the flat route with no call and without the
  `dbarts_sampler_run: ` prefix (dec-B920: no internal names). Alternatives: the status quo,
  `Error in bartcoreSamplerRun(.self, numBurnIn, numSamples, callback) :` and `dbarts_sampler_run: ...`, which
  costs nothing; or no call on every route (`Error: the fit stopped ...`), which needs no front-door wrapping (about
  15 fewer R lines) and matches the `call. = FALSE` the package uses for most of its own refusals. Every other
  engine error keeps its display.
- Call 13, how often the divergence warning comes (critique finding 2). Taken: once per sampler on the R route, as
  on the flat route, re-armed when a write changes k's prior; rbart_vi and hand-driven samplers then warn once.
  Alternative (round 1's recommendation): once per run() call, the two sibling warnings' rule, with a merge added to
  rbart_vi so its Gibbs loop warns once; a hand-driven loop of run(0, 1) would then warn at every step, carrying no
  news since a diverged chain stays diverged.
- Call 7, the sweep number. Taken: the chain's count of sampling sweeps since the sampler was created or restored
  (setState returns it to 0; a warm start builds a new sampler), so the number is the fit's sweep on every route.
  Grow sweeps have their own count within each growFromRoot call and read "grow sweep 2"; they do not advance the
  sampling count. Alternatives: the count within the run, which reads "sweep 12" for the 512th sweep of a bart()
  fit and "sweep 1" on every negative-binomial failure; or a run argument giving the run's first sweep in the fit,
  plumbed through Sampler::run and both bridges, which still restarts on a dbartsSampler. For grow sweeps: one
  counter shared with sampling sweeps, which makes a grown fit's first sampling sweep "sweep 4" after three grow
  sweeps.
- Call 5, the variance surface. Taken: a non-finite fitted variance stops the fit, as "a fitted value" reads; under
  a variance forest sigma is pinned at 1, so without it a heteroscedastic fit has no scale check. Alternative: leave
  it out; the mean fits then go non-finite on the next sweep and stop there, after one draw with NaN variances is
  stored.

## Planner's calls

1. Placement: one check after the variance forest and before the k draws. Alternative: a check of each forest's
   totals right after its finalizeTotalFits, which stops before a later forest's draws read a NaN margin (a
   multinomial's interleaved Polya-Gamma draws), at the cost of a second site. The reviewer probes a multinomial
   fit with a NaN forest for a hang; a hang flips this.
2. The forests' totals and the amplitudes, not `combinedFits()`. Alternative: the combined fits, one array for
   every model, at a softmax per row for multinomial and a blend pass for BCF.
3. A separate pass. Alternative: fold into finalizeTotalFits or the gaussian sigma draw (see Design, 1).
4. k's statistic is checked only where it is read. Alternative: every forest's. A fixed-k forest gathers none.
5. See [Calls taken for ratification](#calls-taken-for-ratification).
6. Grow sweeps run the same check, with their own tests and mutant 15. Alternative: none there, leaving update a
   NaN case to define.
7. See [Calls taken for ratification](#calls-taken-for-ratification).
8. A named exception type. Alternative: a plain std::runtime_error, which tests can match only by text.
9. The cause sentence is fixed text that varies only between a drawn and a fixed k. Alternative: pick the cause
   from the offset's size or k's value, a threshold.
10. The failing chain is left as its sweep left it. Alternative: roll back to the sweep's start, which needs a copy
    of the chain per sweep.
11. update's NaN branch goes, with an assert. Alternative: keep it as a fallback; with the check before every
    caller it would be dead code.
12. The divergence flag is per run. Alternative: sticky for the chain's life, which would name a chain that a
    finite prior has since brought back.
13. See [Calls taken for ratification](#calls-taken-for-ratification).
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
20. Natural routes end to end for every quantity, a test hook for chain and sweep placement, real values in
    tests/cpp. Alternative: natural routes only, which cannot place a failure at a chosen chain or sweep.
21. Reported, not acted on: bartCause's k search fits under chi(1, Inf) for a fifth of the run and takes
    `range(fit.init$k)`; a diverged initial fit now warns there, and its k range was already broken (Inf). Whether
    bartCause guards it is bartCause's question.
22. See call B, [Calls taken for ratification](#calls-taken-for-ratification).
23. The holder's flag is set when the bridge attaches the report, not when R shows the warning; a handler that
    muffles it uses it up, as a handler uses up the flat route's slow-count warning. Alternative: an R-side flag set
    after warning() returns, which cannot tell a muffled warning from a shown one.
24. The k-prior write count lives in the engine, bumped by a write that differs from the prior in force.
    Alternative: re-arm in each bridge setter by hand, which a new setter can miss.
25. Finding 10's gaps (an overflow only when reported, timing-dependent chain naming, setState's wording) are stated
    in Design 1, not closed. Alternative: check `combinedFits()` and the offset sum (call 2's alternative), and
    reword the state check's refusal in this slice.

## Critique and revision

Blind critique, 2026-12-13 (scratch/nfsc-crit/report.md; its probes in scratch/nfsc-crit/probes, run on
scratch/libs/nfsc-crit, built from 3074d6686; read, not rerun). Each finding and how this revision takes it:

1. An overflowing statistic stops fits from about 1e154: taken, call A, the onset in Context, a NEWS line.
2. Once per fit is false for rbart_vi: taken, call 13 is now once per sampler.
3. dbarts.h does not document the error or the warning: taken, comment paragraphs, token unchanged.
4. Grow sweeps are untested and their count undefined: taken, tests/cpp and tinytest cases, mutant 15, call 7.
5. Natural routes exist for every quantity: taken, Context's table, end-to-end cases without the hook.
6. The "variance" name under keepFits = FALSE: taken, Design 5, a test and mutant 18.
7. The stale gp premise: taken, Context and Constraints corrected.
8. The error's display: taken, call B, a classed condition with the front door's call.
9. No hang on any probed route: confirms planner's call 1; recorded in Design 1.
10. Smaller gaps: stated in Design 1 (call 25), not closed.

Also taken: the bitwise sentinel across leaf types (tests/cpp and the C26 identity) and the four added mutants (15
to 18). Rejected: none.

## S2: reported values and rbart_vi's workers

Status: FIXED 2026-12-15 after its review (scratch/nfsc-s2-review/report.md, LAND AFTER FIXES), rebased onto main
1c4ed96f0 with no conflict; BUILT and PLANNED the same day on main 0592c085b, branch nfsc-s2. The dbarts half of the board item's close-out
2026-12-13 paragraph (threads 11 and 32 of scratch/close-out-2026-12-13/follow-ups/threads.md): dec-A563 marked
planner's calls 2 and 25 "decided by dec-B928, a fix owed". The bartCause half is built in the bartCause round.

agent: one opus builder; one opus reviewer who runs the mutants below.
rng: NEUTRAL, every commit: the check reads, and the stored values are the bytes storeSample wrote before.
budget: about 60 lines of engine, 15 of R, 120 of tests; `--preclean` on every install.

### Context

Run on main 0592c085b against scratch/libs/nfsc-s2-base (shipped; probes and logs in scratch/nfsc-s2):

- C31's case (100 rows, y = 1.7e308 * runif(n, 0.9, 1), an offset of 1e308 on alternate rows, bart() with one
  chain): no error, 9841 of 20000 `yhat.train` draws and 50 of 100 `yhat.train.mean` Inf; sigma finite. The forests'
  totals stay finite, and the overflow happens in storeSample's `fitScale * combined + fitShift`, then the offset add.
- The variance forest's reported scale: `variance = TRUE` with y scaled by 1e155 (and 1e160, 1e200) returns every
  `s.train` value Inf with no error; 1e150 is finite. storeSample writes `sigmaScale^2 * combinedVariance`, and
  sigmaScale^2 overflows from about 1.3e154.
- rbart_vi with an offset of 1e300, two chains on two threads: both workers stop with dbartsNonFiniteSweepError,
  clusterMap turns them into "2 nodes produced errors", rbart_vi warns "error running multithreaded, defaulting to
  single" (dbartsFallbackWarning) and reruns serially to the same error.

Read: the reported values are formed in [`Chain::storeSample`](../../src/bartcore/chain.hpp) (training fits through
[`fitsWithoutOffset`](../../src/bartcore/chain.hpp) then the offset add, or the multi-location branch; sigma times
sigmaScale; the variance surface times sigmaScale^2) and in [`Chain::fillDraw`](../../src/bartcore/chain.hpp) (sigma).
Between the check and storeSample only k and the DART weights are drawn, and neither enters a reported fit.

### Design

What is checked, per family and leaf route. [`Chain::firstNonFinite`](../../src/bartcore/chain.hpp) gains the values a
draw reports, each read where the existing value is read, so the order of quantities stands:

| quantity | existing read | added read (the reported value) |
|---|---|---|
| fitted values | each forest's totals; a coupling's amplitudes | the training fits as stored: `fitScale * combinedFits() + fitShift` plus the offset at one location (every family but multinomial, every leaf type, BCF's blend under its post-glue amplitudes); multinomial's K softmax channels, whose category offset enters before the softmax |
| sigma | the drawn sigma | the drawn sigma times sigmaScale (gaussian, aft) |
| fitted variances | the variance surface | the surface times sigmaScale^2, which replaces the plain read: a finite positive scale keeps every non-finite value non-finite, and an infinite scale is itself the failure |
| leaf values | k's statistic | unchanged |

The totals read stays: multinomial reports a finite softmax for a total of -Inf, and BCF stores each forest's totals
(forestFits). Leaf type does not enter: every leaf reports through the same combined fits.

One computation. A new `Chain::formReportedFits()` writes the training fits exactly as storeSample did (each
location's channel under the scale and shift, through the one kernel fitsWithoutOffset also uses, then the offset in
a pass of its own) into a chain-owned buffer, n times the number of reported locations, and tests each value as its
last pass writes it. checkSweep forms it every sweep, before anything else, and passes the result to a const
firstNonFinite; storeSample copies the buffer into the result slab rather than computing it again, so no early return
in the check can leave it a sweep behind. The three helpers are private to Chain, beside allFinite. So the values checked are the bytes stored, under any floating-point contraction,
and storeSample's write is bitwise what it was. sigma reads the existing `Chain::sigma()`
(storeSample and fillDraw use it too), and the variance read multiplies by the same scale storeSample multiplies by,
one rounding per value, through one helper that storeSample, currentVarianceFits and the check share.

Where: unchanged, every sweep, burn-in and grow sweeps included, before k, DART, storeSample and the callback. The
reported fits are formed on every sweep whether or not a draw stores them, so a fit stops at the same sweep whatever
it keeps or names (C31's option (c), checking only stored draws, would move the stop with keepFits and the callback).

Cost. Per sweep: the pass forming the reported fits, which tests them as it writes (BCF a blend pass first,
multinomial a softmax), and on a recorded sweep a copy in place of the former write. C31 measured about 0.1 percent of a sweep at 75 trees
(arm64, a microbenchmark of the pass against a measured sweep). Measured end to end on the laptop (below), the
gaussian cost is under the run-to-run spread; the multinomial softmax added at every sweep cost about 2 percent at
20 trees until the sweep stopped forming the combined fits that nothing read there (builder's call 4).

The error. No new quantity: an overflowing reported fit reads "the fitted values are no longer finite", a reported
sigma "sigma", the reported variance "the fitted variances" (call S2-2). The reported reads make stops reachable
from the response's size alone (a variance forest on a response scaled by 1e160, no offset, k fixed), so the cause
sentence names the response too, one sentence for drawn and fixed k (call S2-5).
The report names forest 0 for the reported fits, as it does for sigma and the variance surface.

rbart_vi. Each worker runs one chain through `rbartViFitCaught`, which returns a chain's error as its condition with
no call (xbartRunChunkCaught's shape). After the cluster stops, rbart_vi raises the first chain's condition, in
chain order, inside `withFitCall(..., sys.call())`, so the classed error carries rbart_vi's call and its class and
fields survive; any other chain error shows without a call, as xbart's do. The serial fallback and its
dbartsFallbackWarning stay for a cluster that cannot start (makeCluster) and for clusterMap's own error, which now
means a worker that could not run the chain at all (dbarts not loadable there, a lost connection).

The workers' dbarts (review finding 6). A socket worker loads dbarts from its own library paths, so a session that
loaded dbarts from a library the worker's defaults do not list first had its workers run another build; with the
fallback gone for chain errors, that showed as an unclear error from inside the chain. rbart_vi's and xbart's socket
workers now get the library the session's dbarts was loaded from first on their paths, ahead of the session's own
(`useSessionLibrary`), before anything loads dbarts there. `sessionDbartsLibrary` reads it from the namespace's
path, and returns NULL for a namespace loaded from a source tree (pkgload::load_all), whose path has no Meta
directory and which no library holds. There no socket worker can load the session's build: rbart_vi goes straight to
a forked cluster, which shares the session's dbarts (on Windows, where none starts, it falls back to one thread as a
cluster that cannot start does), and xbart, whose socket workers are a choice (Windows, RStudio, Positron, R.app,
or parallel = "socket"), runs the units in the session with a dbartsFallbackWarning rather than fork against that
choice (builder's call 5). A cluster the caller passes to xbart as `cl` is not touched: its help says its workers
must load the session's version.

Scope, thread 33. Not closed here, each for a reason:

- Which chain is named when two fail on separate threads: making it the lowest failing chain needs every chain to
  finish the sweep before the report, a barrier per sweep; the first error stops the others today.
- setState's "state is not consistent with this sampler" after a failure: a wording change to the state check's
  refusal (dec-B920), an R-surface change to a path this slice does not touch.
- rbart_vi runs each chain as a one-chain sampler, so its error reads "chain 1" for any chain, serial or parallel;
  naming the user's chain means rewriting the engine's message in R or giving the engine a chain base. Reported.
- Test predictions are not checked (call S2-4), nor an underflow to 0 (finite).

### Calls taken for ratification

The maintainer is away; each is taken by recommendation.

- S2-1. The reported training fits, sigma and fitted variances are checked every sweep. Fits whose reported values
  overflowed now stop: C31's case (an offset of about 1e308 added to fits near the largest double) and `variance =
  TRUE` with a response scaled by about 1e155 or more, where every fitted variance was Inf. 0.9-34 returned Inf in
  the first and had no variance forest. Alternatives: check only stored draws (the stop then depends on what is
  kept); or leave the gap (dec-A563's planner's call 25), which dec-B928's (e) rules out.
- S2-2. The error names the existing quantities. Alternative: a new quantity, such as "the fitted values with the
  offset added", which tells apart a value that overflows only when reported, at the cost of a fifth name a user
  must learn for the same failure.
- S2-3. rbart_vi raises a worker's own error with its class, rbart_vi's call on the classed error, no call on others
  (xbart's rule), and falls back to one thread only when the cluster cannot start or cannot run a chain.
  Alternatives: rbart_vi's call on every worker error; or the fallback kept for unclassed errors, which reruns a
  failing fit serially only to fail again.
- S2-4. Test predictions are not checked. bart()'s test rows are the values predict() gives from the same trees and
  test offset, which no check reads; checking one and not the other would make them disagree. Alternative: check
  stored test predictions (and the variance surface's test rows) where a sweep predicts them, which stops a fit at
  its first kept draw for a test offset near the largest double.
- S2-5. The cause sentence reads "A very large response or offset, or a very small k (or a very small scale in k's
  prior), can cause this." for drawn and fixed k alike (review finding 3). dec-B928 asked for "an error naming the
  likely cause (an extreme offset or k prior scale)"; the response is added because the reported reads stop fits whose
  response alone overflows. Alternative: keep dec-B928's exact words, "A very large offset or a very small scale in
  k's prior" (drawn) and "or a very small k" (fixed), and record the gap.
- S2-6. rbart_vi's and xbart's socket workers load the session's dbarts, from the library it was loaded from; where
  no library holds it (pkgload::load_all) rbart_vi forks and xbart runs in the session with a warning. Alternative:
  record the gap, leaving workers to load whatever dbarts their own paths find first.

### Builder's calls

1. One computation shared by the check and storeSample, through a chain-owned buffer, tested as written.
   Alternatives: a compute-and-test pass with no buffer (no copy, but a second formula whose rounding may differ
   from the stored value under contraction); forming the values twice on recorded sweeps; or a separate test pass
   over the buffer (the first build; one more read of n per sweep).
2. The totals read is kept beside the reported read (multinomial's -Inf total, BCF's stored totals). Alternative:
   drop it where the reported read implies it.
3. The variance read is replaced by the scaled read rather than added beside it.
4. The sweep forms the combined fits after the forests only where the sigma draw or a variance forest reads them.
   Before, a multinomial sweep formed its softmax there for no reader; with the check forming it again, a sweep
   paid two. The scratch it fills is output only (the next sweep's first forest rebuilds the category offset's
   slab), so no draw moves. Alternative: keep the unread softmax and the 2 percent.
5. Under load_all, xbart's socket choice falls back to the session, not to a fork. Alternatives: fork anyway where
   the platform allows (against the reason the socket was chosen); or load the source tree on each worker with
   pkgload (an undeclared dependency on a development tool).

### Steps

1. Engine: `formReportedFits` and its buffer, storeSample's copy, `sigma()` in storeSample and fillDraw, the variance
   scale helper, firstNonFinite's three reads; tests/cpp detection cases. Then builder's call 4.
2. rbart_vi's workers: `rbartViFitCaught`, the rethrow, the fallback kept for setup failures; tests.
3. tinytest: C31's case, the variance-scale case, rbart_vi's two-thread case; test-sweep-check.R joins
   .github/valgrind-targeted.txt; NEWS where the 1.0-0 sweep-check entry stands.

### Tests

tests/cpp (test_sweep_check.cpp): on a chain after a clean sweep, each value finite and its reported value not:
a gaussian total of the largest double (fitScale above 1); a probit total and offset of 1e308 each, on a sampler built
with that offset; BCF's mu amplitude at 1e300 with a mu total of 1e10; a multinomial category offset and total of
1e308 each (the softmax goes NaN); sigma at the largest double under a gaussian's sigmaScale above 1; a variance
surface value of the largest double. Each reported as its quantity, forest 0; put back, clean. A gaussian burn-in
run, response near the largest double and an offset of 1e308 on every other row, stops at sweep 1 naming the fitted
values, though it stores no draw. A run of a sampler
storing training fits gives the same bytes before and after this change (the trio's bitwise gates pin it).

tinytest (test-sweep-check.R): C31's case stops with "the fitted values" and bart()'s call, and through a sampler's
run(5, 5) within the burn-in, which stores nothing (bart() records its burn-in draws, so its sweep number cannot
tell the two apart); `variance = TRUE` with y times 1e160 stops with "the fitted variances"; y times 1e150 still
runs. test-rbart-multithreaded.R:
rbart_vi with an offset of 1e300 on two chains and two threads raises dbartsNonFiniteSweepError with rbart_vi's call
and no dbartsFallbackWarning (warnings counted with withCallingHandlers); `rbartViFitCaught` returns a chain's error
with its class and message and no call; a socket worker started with R_LIBS empty and given the session's library
loads the namespace at the session's path. The cause sentence is pinned whole, fixed k in test-sweep-check.R and
tests/cpp, drawn k in tests/cpp.

### Verification

Builder, arm64 macOS, logs in scratch/nfsc-s2/logs naming the tip sha and library: tests/cpp plain and under
ASan+UBSan; the full tinytest suite, one process, shipped `--preclean`; on the reference build the trio `--bitwise`
(55, 19, 11 identical, no `max |z|`) and the snapshot files; lintr, air, rc-codoc, win-drift, doc-freshness and
verify-anchors; the mutants. Timing: base against tip, alternating, gaussian n = 2000 and 20000 at 75 trees.

Mutants (each must fail a named check; revert with `touch`):

1. firstNonFinite skips the reported fits: C31's tinytest case and the tests/cpp gaussian, probit, BCF and
   multinomial cases fail.
2. The reported fits are tested before the offset is added: C31's case and the tests/cpp probit-offset case fail.
3. The variance read is unscaled: the variance-scale tinytest case and its tests/cpp case fail.
4. sigma is read unscaled: the tests/cpp reported-sigma case fails.
5. The reported fits are formed only by storeSample, the check reading the last kept draw's: the tests/cpp burn-in
   run case and the run(5, 5) case fail. (The four tests/cpp reported-fits cases caught it while firstNonFinite formed
   the fits; TestPeer now forms them as checkSweep does, so only a run reaches the wiring.)
6. storeSample copies a buffer formed before the glue draw (the blend at the sigma draw): the bcf-equivalence trio
   and the tests/cpp BCF reported case fail.
7. rbart_vi's worker error goes back to the fallback: the two-thread rbart_vi case fails (a fallback warning, and
   the call is rbart_vi's only through the serial rerun).
8. The review's R5 (the variance read under sigmaScale, not its square): test-sweep-check.R's 1e160 case fails.
9. The review's J2 (rbartViFitCaught keeps the worker's call): the rbartViFitCaught unit case fails.
10. useSessionLibrary sends nothing (its clusterCall dropped): the worker-library case fails.

Timing, laptop (arm64, shared, load average 2 to 8), base scratch/libs/nfsc-s2-base against tip, shipped,
alternating, one chain and thread, 100 burn-in and 400 kept sweeps; ratio of tip to base medians, 9 rounds each
(scripts and logs in scratch/nfsc-s2/timing). With a separate test pass: gaussian n = 2000 at 75 trees 1.000 and
1.010, n = 20000 at 75 trees 0.988 and 1.007, n = 20000 at 10 trees 0.984 and 1.020 (two sessions). Tested as
written (call 1): 0.995, 0.999 and 0.997. The run-to-run spread is about 1 percent, so no cost is resolved at 75
trees. Multinomial K = 3, n = 5000, 20 trees, 200 burn-in and 100 kept sweeps, 7 rounds: 1.020 before call 4 and
0.988 after. Not run: bench-sampler.R compare on a quiet machine (maintainer-run).

## Landing note (follow-up)

The stop's text now ends in one of two cause sentences, chosen by whether k is drawn (`NonFiniteSweep::describe`):

- k drawn: "A very large response or offset can cause this. So can a very small scale in k's prior."
- k fixed: "A very large response or offset can cause this. So can a very small k."

A mix of forests keeps the drawn ending. rbart_vi names the chain that failed: `rbartViNameChain` sets the chain number in the message and `$chain`, on the serial path inside `withFitCall` and on the parallel path from the chain's index in the parent. The ledger entry is dec-A600.
