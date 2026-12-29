# several-forests-rows: a fit and a sampler of several forests at new rows

Status: LANDED, slices 1 to 3 and then slice 4 ([Landing](#landing)). Planned
2026-12-29 on main 838bbf76d and revised the same day from its blind critique. Two board items
built as one feature: several-forests-test-rows (slice S5 of [engine-abstractions.md](engine-abstractions.md), with
its D1) and predict-in-the-loop. Rulings: dec-B985, dec-B988 (`test =`, each forest's part, `keepForestFits`),
dec-B1115 (the loop, `current = TRUE`, saved draws stop), dec-B1092 (a table a term reads keeps the fit's value),
dec-B942 and dec-A760 (at() rows follow the offset), dec-B743, dec-B748, dec-B671, dec-B1119 (no guard against
phantoms). [ran] is a run on a library of 838bbf76d, scripts p1 to p6 and r1 to r5 in
scratch/several-forests-rows/probes, or p1 to p5 in critique/ beside it; [read] is the source.

agent: slices 1 and 2 one opus implementer, 3 and 4 a sonnet one; one opus review over 1 and 2 that runs the mutants;
one sonnet review over 3 and 4; one merge at the end.
rng: neutral, bit for bit. Nothing new draws a random number and no training draw moves.
window: 1.0-0. 0.9-34 had no several forests, no basis and no `keepFits`, so nothing released changes.
budget: about 1,220 lines, 550 of them package code; about 32 agent-hours, reviews and a fix round included
([Slices](#slices)).

## Goal

A fit of several forests takes `test =`, rows or `at()`, and returns the combined test fits and each forest's. A
sampler of several forests predicts at any rows from its current trees and the basis in force, so a loop that draws a
basis gets out-of-sample draws at each step. Saved draws stop once a basis was changed while they were kept.

## What a user writes

```r
fit <- bart(y ~ forest(x1 + x2) + forest(x1, basis = z), d, test = nd)   # test = at(z = list(0, 1)) too
fit$yhat.test                                              # the sum, as in any fit
fit$forestFits.test                                        # draws x rows x forests, as forestFits
extract(fit, type = "forest", sample = "test")             # contribution = TRUE too

k <- 1
s <- dbarts(y ~ forest(x1) + forest(x1, basis = I(x2^k)), d, test = nd,
            control = dbartsControl(n.chains = 1L, n.samples = 1L))
drawK <- function(s, r, k) {                               # one Metropolis step, flat prior on k
  k.new <- k + rnorm(1, 0, 0.06)
  fit.new <- s$predict(d, bases = list(NULL, d$x2^k.new))  # the current trees, another basis
  log.ratio <- sum(dnorm(d$y, fit.new, r$sigma, log = TRUE) - dnorm(d$y, r$train, r$sigma, log = TRUE))
  if (log(runif(1)) < log.ratio) k.new else k
}
r <- s$run(200L, 1L)
for (i in 1:1000) {
  k <- drawK(s, r, k)
  s$setForestBasis(2, ~ I(x2^k))                           # x2 from the sampler's data, k from here
  r <- s$run(0L, 1L)
  r$test                                                   # nd, with this k
  s$predict(other)                                         # other rows, with this k
}
s$setTestPredictor(other)                                  # or new test rows before a draw
s$predict(other, current = TRUE)                           # where the sampler keeps trees
s$setForestBasis(2, d$x2^k); s$predict(other, bases = list(NULL, other$x2^k))   # numbers, at new rows
```

This loop runs today with `$predict` put together by hand [ran, r2]: 3,000 steps, a quarter of the moves taken, k 2.15
(sd .12) where the data had 2. Today `test =`, `$predict`, `$setTestPredictor` and `$setTestPredictorAndOffset` stop,
and `~ I(x2^k)` stops with "object 'x2' not found where the formula was made" [ran, p1].

The help says two things about loops. A basis is the same in every chain, so a loop that draws one runs one chain in
each sampler (`k` scored on four chains' draws had an sd of .07 for .13 [ran, critique p4]). A drawn variable that is
also a column of the data is given as numbers, `$setForestBasis(2, z)`: `~ z` is the data's `z` at every step.

## Context

- **The sum.** A row's location is `shift + scale * sum_f (B_f a_f) m_f`, plus the offset:
  [`combinedFits`](../../src/bartcore/combiner.hpp) forms it from the last forest down.
  [`addTestFits`](../../src/bartcore/chain.hpp) already fills each forest's own test total;
  [`storeSample`](../../src/bartcore/chain.hpp) writes NaN because
  retired: [`testFitsAreDefined`](../../src/bartcore/combiner.hpp) is false for amplitudes. No leaf moves between a forest's
  test total and the stored draw [read, twice]. By hand, from `$predictForests`, `$getForestAmplitudes` and the scale
  and shift of `$getLeafPrior(1L)`, the sum is `$run()$train` within 1e-13 [ran, p3; critique p2].
- **Replay.** [`predictColumns`](../../src/bartcore/sampler.hpp) picks saved or current trees by one local,
  `savedTreeCapacity() > 0`.
- **Bases at new rows** exist in R for a fit: [`replayForestBasis`](../../R/model.R),
  retired: [`resolveForestBases`](../../R/generics.R), retired: [`atFitBases`](../../R/at.R) and the sum in
  [`predictBlend`](../../R/generics.R). [`buildCodeBasis`](../../R/forestBasis.R) keeps the value of `k` with the term,
  so moving `k` in the workspace moves no prediction [ran, p3].
- **What the sampler keeps of its data.** The predictors, and in the slot `read.values` the variables that a formula
  read and no predictor column holds ([`withReadValues`](../../R/at.R)): `x2` here. For test rows nothing keeps them.
  A term's own `training` values are the creation's copy of variables from outside the data.
- **The record that goes.** retired: [`recordReplacedBasis`](../../R/forestBasis.R), `markReplacedBases`, `isBasisReplaced`,
  the forests' flags of [`KeptDraws`](../../src/kept_draws.hpp) and
  retired: [`bartcore_markReplacedBases`](../../src/R_interface_bartcore.cpp). The sigmas, amplitudes, thresholds and shapes
  that KeptDraws keeps beside the trees stay: `predict()` pairs each draw with its own.
- **`keepTrainingFits = FALSE`** still leaves `forestFits` on the fit [ran, p5]; dec-B988 has it go.

## The shape

One rule: **a forest's basis is held at the training rows and at the test rows, and both are the basis in force.** The
engine multiplies; R makes the values.

**Engine.**
- The store holds the test rows' bases beside [`testOffset`](../../src/bartcore/data.hpp), borrowed as that is, once
  for all chains: for each forest a row-major block and its width, none for a forest with no basis.
- `AmplitudeForestCombiner` gets [`combinedTestFits`](../../src/bartcore/combiner.hpp): the loop of `combinedFits`
  becomes one private function of (bases, fits, rows, out) that both call.
- `testFitsAreDefined` goes everywhere (combiner, chain, sampler, `SamplerShape`), with the NaN branch: every model
  now has test fits. `storeSample` asks the combiner wherever there is one.
- `Results` gets `forestTestFits` and its stride, filled from the forests' `totalTestFits`, with an internal channel
  bit of its own; [`provideObserverScratch`](../../src/bartcore/sampler.hpp) has room for one more claim (9 of 10
  used). `predictTest` is true where either test channel is wanted.
- `predict`, `predictPerForest` and `predictVariance` take `bool current`, passed to `predictColumns`, whose local
  becomes `savedTreeCapacity() > 0 && !current`. The virtuals of [facade.hpp](../../src/bartcore/facade.hpp) change:
  build with `--preclean`.
- Finding 8, one pass over the test rows: `storeSample` gives [`scaleAndShift`](../../src/bartcore/chain.hpp) the test
  offset. Where the offset follows the training rows' (`testOffsetFollows`, since at() landed) it is summed a setting
  at a time, and the second pass, [`addFollowedTestOffset`](../../src/bartcore/data.hpp), stays. The order of the sum is the
  same, so the values are the same bits.

**Bridge.**
- One new entry, `bartcore_setTestBases(ptr, bases)`, copies the blocks into the holder. R calls it where it calls
  [`linkTestRows`](../../R/atTest.R) (`linkTestOffset` when this was planned): at creation, re-creation, and inside [`installTestSet`](../../R/bartcore.R),
  whose rollback covers it. `bartcore_setForestBasis` takes the test values as an argument, both blocks checked and
  copied before either is written.
- [`bartcore_run`](../../src/R_interface_bartcore.cpp) allocates `forestFits.test`, under the switches of
  [Memory and the switches](#memory-and-the-switches); [`takeChannels`](../../src/fit_draws.hpp) scales it as it does `forestFits`.
- The three predict entries take `current` and then skip [`refuseEmptyTreeStore`](../../src/bridge_core.cpp).
- Gone: retired: [`refuseUndefinedTestFits`](../../src/bridge_core.cpp), `testFitsAreUndefined`, "test predictors" in
  [`refuseForestComposition`](../../src/sampler_build.cpp), the last arm of
  retired: [`refuseMultiForestTestOffset`](../../src/R_interface_bartcore.cpp) (the softmax arm stays), and the record above.

**The flat C API.** No declaration changes. `dbarts_sampler_setTestOffset` takes amplitude forests, as R does, and its
comment says so. `dbarts_sampler_predict` still refuses several forests, there being no argument for the bases. A
compiled callback sees the combined test fits, not each forest's; a field can be appended when someone asks.

**R.**
- `blendForests(perForest, amplitudes, bases, scale, shift)`: the one place in R that sums. `$predict` of an amplitude
  sampler is [`predictForestsCodedTest`](../../R/dbarts.R), the amplitudes (the current ones, or the kept draws'), the
  bases, then the offset; `predictBlend` calls it too.
- `basesInForce(sampler, rows, bases)`: each forest's basis at a frame of rows, from its term by `replayForestBasis`,
  or from `bases`. It is `resolveForestBases` split from the fit object, with one set of messages.
- **`$setForestBasis` with a formula** reads a name in the sampler's data and then where the formula was written. "The
  data" are the predictors and `read.values`, never a term's `training` nor `outside.values`: a `w` that only the
  workspace has is read anew at each call, as on main. And they are read only where the user gave data, a frame or a
  matrix. A sampler from a formula with no `data` took everything from the workspace, its `read.values` too:
  `offset = log(w)` puts the creation's `w` there, and `~ w` would give that one for good [ran, r4]. The condition is
  the one [`objectBasisSource`](../../R/forestBasis.R) has for a basis beside a data object. The forest's `basis.term`
  becomes the new term with its constants; with numbers there is none. The label stays the one of creation.
- Two slots of the data object: `bases.test`, and `read.values.test`, the variables of the test rows that a basis
  reads and no predictor column holds. `createEngine` hands the first to the bridge, so copy, save and reload need
  nothing else; the second lets a new formula be worked out at the test rows already in.
- **at() rows.** [`samplerAtSet`](../../R/atTest.R) makes their bases as `atFitBases` does: replayed where a setting
  touches the basis, else the training rows' own, stacked. `$setForestBasis` by formula remakes the bases alone, so no
  tree routes a test row again. After `$setPredictor` the rows follow and their bases wait for `$setForestBasis`, as
  the training basis does [ran, critique p5] and as dec-A760, call 9, has the offset wait; the help of `$setPredictor`
  says to set the basis again. Where the number of settings changes, a basis that
  reads a variable set is made again at once.
- **After numbers** nothing says what the basis reads, so `at(z = )` could give a contrast of 0 in silence.
  `$predict(at(), bases = )` then needs that forest's values, one a training row or one for each row and setting
  ([`atPerRow`](../../R/at.R)), and stops without them. A basis as created keeps at.md's rule: it was written as code.
- `linkTestOffset` links amplitude forests too (its condition becomes "not multinomial"), so dec-A760 holds for them.
- A field `basisChanged` on the sampler, set where `$setForestBasis` runs while the sampler holds saved draws, never
  cleared, carried by `copy()` as `testOffsetNoted` is. `refuseChangedBasis(sampler)` replaces `refuseReplacedBasis`
  at its four callers (`predict()` of a fit, at() on one, the survival curves, pdbart) and is asked by `$predict`.
- **`pdbart()` on a sampler** stops today only because `$setTestPredictor` does [ran, critique p4].
  [`pdbart.drawsAt`](../../R/partialDependence.R) hands `basesInForce` its rows with the grid value set, with trees
  kept and not; a forest of numbers stops, naming `$predict`. About 15 lines.
- [`runWithBurnIn`](../../R/bart.R) takes the test rows out for the burn-in and must put their bases back with them.
- Hazard: the test subjects' bases are repeated over the periods where their rows are
  ([`expandHazardTest`](../../R/dbarts.R), and at() rows' in `samplerAtSet`): about 6 lines.

The message, plain and the same at every door: "the basis of forest "I(x2^k)" was changed with $setForestBasis while
the sampler kept draws, so its saved draws cannot predict at new rows; for the current trees use fit$fit$predict(rows,
current = TRUE)" (from a sampler: "use current = TRUE").

**What later work needs of it.** S2 of [test-mutations.md](test-mutations.md) replays each forest apart per setting and
then sums: it calls `basesInForce` and `blendForests` once a setting. S3 keeps the rows stacked and reads codes through
a row map: the bases have one row per stacked row, so the engine's sum stands. The stored leaf map (dec-B990) is per
forest and holds no basis, so a changed basis leaves it good.

## Memory and the switches

| kept per draw | size | dropped by |
|---|---|---|
| `yhat.train` | 8 n | `keepFits`, `keepTrainingFits` |
| `forestFits` | 8 n F | `keepFits`, `keepTrainingFits` (new), `keepForestFits` |
| `yhat.test` | 8 n.test | `keepFits` |
| `forestFits.test` | 8 n.test F | `keepFits`, `keepForestFits` |

1,000 draws, 10,000 test rows, 2 forests: 160 MB beside 80 MB. A forest's basis stays on the fit where its fits at
those rows do (`bases`, and the new `bases.test`); without them `basis.summary` stands in, as now (dec-B748). In the
sampler: 8 bytes per test row and basis column, held once in R and once in the engine; 8 per test row for each kept
variable; the test rows' leaf map over all forests' trees, 1 byte a row, tree and chain. `$predict` holds each forest's
replay while it sums, F times its result. [`hazardFitBytes`](../../R/dbarts.R), the one estimate there is, gains the
two forest channels: about 8 lines.

## With the rest of the package

- **Amplitudes**, held or drawn, a **factor basis** and a **shared total**: the same sum holds on all [ran, p5].
- **Multinomial**: its own test sum (the softmax) and category offsets stay; `current = TRUE` works on it, on a
  variance forest's pair and on one forest, being the replay's argument.
- **Hurdle, multinomial, `rbart_vi`, `xbart`** refuse a `forest()` term with a basis, and several forests refuse a
  **variance forest** and **storage = "single"** [ran, p2]: unchanged. The sum would stand under single storage.
- `$samplePriorPredictive` still refuses several forests, for its own reason (the amplitudes are not drawn there).
  `$predictForests` still takes no `at()`.

## Decision

Answered 2026-12-29 (dec-B1122): an argument at the sampler's setters, `$setForestBasis(basis.test = )` and
`$setTestPredictor(bases = )`, and none at creation. The question as it stood:
**for a basis given as numbers, how does a user give its values at the test rows, at creation and
at `$setForestBasis()`?** The options written out, with the facts, are in
scratch/several-forests-rows/decision.md. Slice 4 was all that hung on it. Until then a
basis of numbers and test rows did not go together: `dbarts(test = )`, `$setTestPredictor()` with such a basis, and
`$setForestBasis()` with numbers while test rows are in, each stopped and changed nothing. `bases` on `$predict` did not
hang on it: dec-B1115 rules it.

## Calls made

Each with its alternative.

1. The engine sums the test fits a run records; R sums `$predict`'s. In a run, callbacks and `keepForestFits = FALSE`
   then need no array of each forest; at new rows the bases live in R, and S2 wants the forests apart. The two agree to
   rounding, about 1e-14, where one forest agrees bit for bit [ran, p2]. The alternative, one sum in the engine for
   both, gives the bits, at the cost of passing bases and amplitudes through three layers.
2. Saved draws stop after any `$setForestBasis` made while draws are held, the same values among them, and for good, a
   later `$run` that overwrites them all included. The alternative is to compare values, or clear the mark when the
   store turns over: the bookkeeping the maintainer declined.
3. `predict(fit, rows, type = "forest")` and `$predictForests(rows)` go on answering after a change: no basis is in
   those numbers. A user who kept each draw's `k` and amplitudes can so still sum the saved draws at rows chosen after
   the loop [ran, r5: within 1e-13], which dec-B1115's cost says cannot be had. The alternative is the ruling to the
   letter: both stop unless `current = TRUE`.
4. A state installed from another sampler (`$setState`) carries no mark. The alternative keeps the "replaced" rows for
   that call alone.
5. The formula can read what the sampler keeps, not every column of the frame at creation. The alternative keeps every
   column, for bases not yet written.
6. The fit's `bases.test` is new, for `contribution = TRUE` (D1 says the fit keeps them). The alternative reads them
   from the sampler, which a fit without `keepTrees` does not have.
7. `predict()` of a fit gets no `current`: it means the fit's draws. Its error names the sampler's.
8. `forestFits.test` is the name on `$run()`'s list and on the fit, as `forestFits` is on both.

## Constraints

No draw moves; no new dependency; nothing in the C header but comments. No guard that only a hand-built call meets
(dec-B1119): none for `current = TRUE` where no trees are kept, none in `bartcore_predict`, which R does not reach with
amplitudes. Out of scope: S2, S3, at() in `$predictForests`, several forests in the C API's predict, and the leaf map
made at the first run that wants it, which is an item of its own.

## Slices

One branch. Lines are package code / tests / help and records.

**Slice 1, engine and bridge (engine tier). 230 / 190 / 30; about 9 hours, review 3 with slice 2.** Steps:
1. The store's test bases, the shared sum, `combinedTestFits`; `testFitsAreDefined` and what read it go, with the
   eight design notes that name it (five say it is false here; a link to a symbol that is gone fails doc-freshness).
2. `forestTestFits` through `Results`, `DrawInfo`, the observer's scratch and `takeChannels`.
3. `current` through the facade and the bridge's three predict entries. 4. Finding 8.
5. `bartcore_setTestBases`; the control's `keepForestFits` slot, read by the run bridge with the new reach of
   `keepTrainingFits`; the test offset for amplitudes.

Gates: `tests/cpp`, the whole R suite, the equivalence trio with every scenario identical, the four snapshot files.

**Slice 2, the loop at new rows (R surface, with a bridge deletion). 130 added, 140 gone / 120 / 55; about 6 hours.**
1. `blendForests` and `basesInForce`; `predictBlend` and `resolveForestBases` stand on them, values unchanged.
2. `$predict` for several forests, with `bases`, and with at() rows; `current` on `$predict` and `$predictForests`.
3. The formula read in the sampler's data; the term in force.
4. `basisChanged` and its message at every caller; the record removed in R, bridge and tests/cpp
   ([test_marks.cpp](../../tests/cpp/test_marks.cpp)'s entry).
5. test-replaced-basis.R rewritten, shorter; dbartsSampler-class.Rd, forest.Rd and bart.Rd, with the loop as an example.

**Slice 3, test rows, the bases by formula (R surface). 155 / 150 / 75; about 7 hours, review 2 with slice 4.**
1. The refusals in [`dbarts()`](../../R/dbarts.R) and [`dbartsSpec`](../../R/spec.R) go; the bases at the rows of
   `test`, the two slots, `runWithBurnIn`, hazard.
2. at() rows, and what they do after `$setPredictor`, `$setOffset` and `$setForestBasis`.
3. New rows, and one column of them, by `$setTestPredictor`; a new formula at the rows already in.
4. `forestFits.test`, `bases.test`, `extract(sample = "test")`, `keepForestFits` in `dbartsControl` and `bart`, the
   at() margins ([`withAtChannels`](../../R/atTest.R), `atTrailing`), the memory estimate, `pdbart()` on a sampler.
5. Help: bart.Rd, dbartsControl.Rd, the Memory section of dbarts-package.Rd. NEWS: `forest()` terms take `test =`;
   `keepForestFits`. [feature-matrix.md](../design/feature-matrix.md) note f15 and the test-rows bullet turned with the
   four "test rows bcf" cells of [composition-matrix.R](../../benchmarks/R/composition-matrix.R), in one commit; the
   pins of the old refusals in test-bcf.R, test-bcf-creation.R, test-bcf-r5-surface.R, test-bcf-mutation-pins.R,
   test-formula-terms.R, test-forests-shared-total.R and test-at-fit.R.

**Slice 4, numbers at the test rows (R surface), after [Decision](#decision). 35 (45 with an argument at
creation) / 40 / 10; about 2 hours.** 1. `$setForestBasis()` with numbers while test rows are in. 2. `$setTestPredictor`
and `$setTestPredictorAndOffset` with such a basis. 3. Creation. 4. The stops these replace, and the help.

The 550 lines are the critique's 520 with pdbart, the hazard rows and the estimate (15, 6 and 8) put in. The hours start
from the board's 18, with 5 of review and 3 for a fix round. If slice 1 passes 14 hours, stop and report.

## Tests that can fail

- **tests/cpp**: test rows that are other than the training rows (some of them, twice, in another order) give those
  rows' training fits within 1e-12, on 1, 2 and 3 forests, a two-column basis, a shared total and an offset; each
  forest's test channel is its own `totalTestFits`; a plain test offset gives the bits of the two-pass write, a
  following one its sum; `current` on a sampler with saved draws is the live replay bit for bit, for fits, forests and
  variance; a changed basis routes no tree again (`Path::testTreeRouted`); the training totals keep their scale after a
  prior draw (`resetPriorForestTotals`), which no test sees today (S5).
- **The loop**: 30 steps that draw `k`, 2 chains, gaussian, probit and logistic, an offset. At
  `d[c(9, 3, 3, 40), ]`, `$run()$test`, `$predict()` and those rows of `$run()$train` agree within 1e-10, by formula and
  (`$predict`) by numbers. A basis worked out from the training `x2` is off by 4.6 there [ran, r2]. The same loop with
  `test = at(x2 = list(x2, 1))`: the first setting is `$run()$train`, the second `$predict()` at rows made by hand. The
  draws are bitwise those of the loop on main written as `~ I(d$x2^k)`. With trees kept, the same by `current = TRUE`.
- **Written by hand**: one case each of `$predict` and `$run()$test` whose bases and sum are typed out in the test, with
  no function of the package that both sides share.
- **Data before workspace**: `x2` changed in the workspace changes nothing in `~ I(x2^k)`, and `k` is found in a
  function's frame; a `w` that only the workspace has, changed twice, is read anew each time; the same in a sampler made
  with no `data` and `offset = log(w)`.
- **A fit**: `yhat.test` and `forestFits.test` are `predict(fit, nd)` and `predict(fit, nd, type = "forest")` within
  1e-10, with a numeric basis, a factor and a shared total; at at() with 3 settings against 2 forests, so that a swapped
  margin shows; hazard; an offset, given and followed. `yhat.test` is shift + offset + contributions.
- **After numbers**: `$predict(at(z = list(0, 1)))` stops; with `bases` it is `$predict` at the rows by hand.
- **After `$setPredictor(x2)`** with `basis = I(z * x2)` and at(z = ) rows in: `$run()$test` at z's own values is
  `$run()$train`, before `$setForestBasis` and after it.
- **One test column replaced** that the basis reads: `$run()$test` is that of a sampler given the whole rows.
- **`pdbart(s)`**, trees kept and not: one curve is the mean of `$predict()` over the rows by hand.
- **The stop**: no trees kept, a change stops nothing; `keepTrees = TRUE` and the change before the first kept draw,
  nothing either; with draws kept, `predict()`, with `bases` too, at(), pdbart and the survival curves stop and name
  `current = TRUE`, after a put-back, a rerun, a `copy()` and a save and load; `extract()` and `type = "forest"` answer.
- **The switches**: a table of the 8 settings of `keepFits`, `keepTrainingFits` and `keepForestFits`, with and without
  test rows, one forest and several: which elements are there and their shapes, one cell's values against `predict()`.
- **Round trips**: a copy, and a save and reload, each then given a new `k` by formula and run: `$run()$test` is the
  original's, which it is not if `read.values.test` was lost.

Mutants the review runs: the training basis, or the training `x2`, at the test rows; every forest summed with forest 0's
fits; the forests' test channels swapped; the scale put on the shift; the offset added twice; `current` ignored for the
forests alone; chain 1's amplitudes used for every chain; the current amplitudes used for saved draws; the term in force
left the first one; the workspace before the data; `training` read as data; the mark set with no draws kept; the mark
lost in `copy()`; the test bases not made again on a change of basis, on one column, after burn-in; at() bases remade in
`$setPredictor`; settings stacked before rows; `keepForestFits = FALSE` dropping the training channel alone;
`keepTrainingFits = FALSE` leaving `forestFits`.

## Verification

```sh
R CMD INSTALL --preclean -l <lib> .                   # slice 1 changes virtuals
cd tests/cpp && make && ./test_bartcore               # exit 0
tools/local-checks.sh <lib>                           # once, on the reported commit: all pass
grep -rn 'testFitsAreDefined\|testFitsAreUndefined\|eplacedBas\|markBases' src R tests/cpp   # nothing
```

The equivalence trio and the snapshots as [RNG classes and their gates](README.md#rng-classes-and-their-gates) says for a neutral change:
every scenario "identical draws", none skipped. `composition-matrix.R` with the turned cells: no mismatch. rc-codoc for
the new arguments and slots. Then the ledger entry for the calls above, this Status line and a Landing note, S5's
Status in engine-abstractions.md, and both board items Done.

## Landing

Slices 1 to 3, 2026-12-29, branch several-forests-rows on main 28f21014c: the engine sums the forests at the test rows
(slice 1), a sampler predicts from its current trees and the basis in force (slice 2), and a fit and a sampler take test
rows, each basis worked out there from its code (slice 3). Slice 4 is below.

What came out other than planned:

- **Test rows of no rows** are taken, as with one forest, and have no bases.
- **Another number of settings.** A basis that reads a variable `at()` sets is made again at once; the plan had the
  change stop where such a basis was not the same in every setting.
- **`pdbart()` on a sampler** gives each row its basis at the value set. Over `log(x)` with a basis on `x` it stops and
  names `at(x = )`.
- **A basis on a matrix of the predictors** is worked out from its columns, so one column replaced reaches it.
- **Cost.** `$setForestBasis(2, ~ I(x2^k))` takes 1.4 ms at 1,000 rows and 5 predictors and 1.8 at 41, for 2.3 and 3.3 as
  first built; numbers take 0.12. Arithmetic on columns and single numbers is stored without a trial on other rows,
  which gives the same record.
- **Size.** About 640 lines of code more in R/ and src/ than main, blank lines and comments left out, for the 550
  planned.

Reviewed in two parts, with mutants, and again after the fixes. No draw moves: the equivalence harnesses are bitwise the
baselines' (61, 19 and 12 scenarios, none skipped), and composition-matrix.R agrees in 347 of 347 checks. The leaf map
made at the first run that wants it (S5 of engine-abstractions.md) is not here and is an item of its own.

Slice 4, 2026-12-29, branch numeric-test-bases on 53abc7381, R surface: `bases` of `$setTestPredictor` and
`$setTestPredictorAndOffset`, read as `$predict`'s is and by the same code, and `basis.test` of `$setForestBasis`. Each
call that needs the values and is not given them stops, changes nothing and names the argument; nothing new is stored.
Over 20 steps that draw the basis `$run()$test` is `$predict(bases = )` to 1e-10, and the training draws are those of a
sampler with no test rows, bit for bit. 62 lines of code for the 35 planned: `$setTestPredictorAndOffset`, a new column
of the rows, messages that say what to do at each call, and new predictors that change the number of settings.
