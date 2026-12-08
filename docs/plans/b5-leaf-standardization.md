# b5-leaf-standardization: one moments function for a leaf covariate, its range, its infinite values, its texts

Status: LANDED 2026-12-08 (landed with 41e92e2f2; the draw-changing commit is a11a24514). Planned 2026-12-03 and
revised after the blind critique the same day. Builds four board items
as one engine slice: leaf-covariate-moments-one-function (dec-B725), leaf-covariate-moments-range,
leaf-covariate-infinite-value and leaf-standardization-text-fixes (dec-A287, dec-A288, dec-A291). The plan's
three first questions were settled as agent calls on their recommendations
([Settled in planning](#settled-in-planning)); the one question left for the maintainer
([Question for the maintainer](#question-for-the-maintainer)) was built on its recommendation.

agent: one opus implementer; one opus reviewer who runs the mutants under Verification.
rng: SHIFTING for fits with a linear or gp leaf whose center or scale moves (see [What moves](#what-moves));
NEUTRAL, bit for bit, for every other fit. The moments commit is the only one that moves a draw.
window: none; linear and gp leaves are new in 1.0-0 (0.9-34 had none), so nothing released changes.
budget: about 870 lines ([Size](#size)); `--preclean` on every install (a facade virtual is added).

## Goal

A linear or gp leaf covariate's center, scale and rounding test come from one moments function, read over the
rows in by one rule, in three passes over values scaled by a power of two, the corrected mean the center of
every column (dec-B725). Its scale is the column's sd at both ends of the double range (a denormal column's to
the denormal grid). Every install of a leaf covariate's values or constants leaves a finite positive scale and
a finite standardized value on every gathered row, or is refused before anything moves, an infinite value
named as such; a re-derivation that would break it keeps the numbers in force. The keep warning and the help
say what the test tests, and the placeholder mark reads the rows in the likelihood now, every row where fewer
than two are in.

## Context

Premises, run on main for this plan (library scratch/libs/b-1203-small, main at 2118a29de in shipped mode;
data.hpp, model.hpp and the leaf R code are unchanged from there to the base 8c86ba3cf; scripts in
scratch/b5-leaf-std/probes, the critique's in scratch/b5-leaf-std/critique-probes):

- Infinite value (p1-inf.R). 199 uniform values and one Inf in `z`, `linear("z")`, `sigest = 0.3`: 200 of
  200 fitted values NaN, no message; the same under `gp("z")`; the same under `linear("z")` with the Inf on a
  row of weight 0, outside the likelihood, where a gp fit runs, 200 of 200 fitted values finite (dec-A486).
  Without `sigest`: "unable to obtain a starting estimate of sigma: predictor 'z' has
  infinite values; remove them or provide 'sigest'", whose second remedy leads to the NaN fit. `$setPredictor`
  with one Inf in `z`: accepted silently under `updateStandardization = FALSE` and `TRUE`, every training
  fit non-finite after; so are `$setPredictor(forceUpdate = "partial")` and
  `updatePredictorPerObservationJointly()` (c1-partial.R, all 200 rows installed, 200 of 200 fits
  non-finite). Predicting at `z = Inf` (p1b-predict.R): a linear leaf draws NaN, a gp leaf its prior mean.
- A finite column can break every fit the same way (c2-stdoverflow.R): 199 rows at 1e-150 times uniform and
  one row of weight 0 at 1e160, a finite range, 200 of 200 fits non-finite. The condition is a standardized
  value `(z - center) / scale` that is not finite on some gathered row, a row out of the likelihood entering
  as 0 times Inf.
- lm (c3-lm.R) refuses an Inf on a row in the likelihood ("NA/NaN/Inf in 'x'") but takes one on a row of
  weight 0, fitting the other rows and returning -Inf as that row's fitted value.
- Range (p2-range.R, p2b-range.R). The same uniform column multiplied by a constant: scale relative error
  -1e-16 at 1e153, Inf from 1e154 (the leaf term then reads zero on every row); 4e-12 at 1e-156, 6e-9 at
  1e-158, 3e-4 at 1e-160, and the placeholder 1 from 1e-162 down. With the power-of-two scaling, two values
  at plus and minus 1.5e308, or frequency counts 0.5 and 0.5 + 1e-10 over a range of 1e305, still give scale
  Inf (c4-emulate.R, the three passes emulated in R doubles).
- Center (p3-center.R; c5-center.R). The corrected mean differs from the mean through the sum on 40% of
  uniform columns of 200 rows, 87% of N(1000, 1) columns of 200, 39% of columns of the integers 1 to 10, 78%
  of uniform columns of 5,000. At 1e5 values `1000 + 1e-10 * runif` it misses by 435 ulps, and the sd taken
  about it is 98% too large; that column is not caught by the rounding test (relative spread 2.9e-14).
- Mark (p4-mark.R). A gp leaf stating its lengthscale over a column at 0.3 and `0.1 * 3` on the rows in, four
  rows of weight 0 holding 0.1 to 0.9: records scale 1 under precision weights and NA under frequency weights.
- Texts. The keep warning ([`warnScaleKept`](../../R/bartcore.R)) says "fewer than two values of the leaf
  covariate x that differ by more than rounding are in the likelihood", and the sampler help says "at values
  that differ by rounding only" in four places and in the method texts of `setData`, `setWeights` and
  `setPredictor`. Both are false of a column the test catches that holds one value apart by more than rounding
  among many equal ones (dec-A288's case): the test is a norm.

Code as it stood at the plan's base (the three helpers it names that the slice deletes are written without links):

- [`standardizationMomentsForColumn`](../../src/bartcore/data.hpp) takes the mean through a plain sum and the
  sd through plain squares, two branches (counts and none), two passes each;
  `leafCovariateMoments` wraps it with
  `correctedMean` and [`deviationIsRounding`](../../src/bartcore/data.hpp),
  five passes in all; `spreadIsRounding` is called by nothing.
  [`deriveLeafMoments`](../../src/bartcore/model.hpp) counts the rows again to word its refusal. The rows rule
  is written out six times.
- The mark: [`standardizedColumnHasSpread`](../../src/bartcore/model.hpp) takes counts only
  (`Chain::frequencyCounts`), with its own fewer-than-two-positive fallback; the rows in are built by
  [`Sampler::leafRowsFrom`](../../src/bartcore/sampler.hpp) and `Sampler::withCounts`.
- Refusals: [`LeafStandardizationError`](../../src/bartcore/model.hpp) carries `observed` and `rounding`; the
  bridge words it in [`leafStandardizationMessage`](../../src/R_interface_bartcore.cpp) at three doors
  (`LeafRefusalDoor`: creation, setData, fold). `$setData` tests before anything moves through
  [`Sampler::refuseLeafDerivation`](../../src/bartcore/sampler.hpp). `$setPredictor` validates new values in
  the pre-validation loop of [`Sampler::runPredictorTransaction`](../../src/bartcore/sampler.hpp) and
  re-derives after the install through [`Sampler::rederiveStandardization`](../../src/bartcore/sampler.hpp),
  where a column holding too little keeps its numbers; `$setWeights` and `$setActiveRows` re-derive the same
  way. The partial update runs [`Sampler::updatePredictorPerObservation`](../../src/bartcore/sampler.hpp) and
  the joint one [`updatePredictorPerObservationJointly`](../../src/bartcore/facade.hpp), each drawing a scan
  permutation first; neither re-derives (`updateStandardization` is refused with `"partial"`).
- R: [`estimateStartingSigma`](../../R/spec.R) is reached from [`resolveSamplerSpec`](../../R/spec.R) and,
  separately, from [`xbart`](../../R/xbart.R), which skips it where `sigest` is a function (estimated per
  fold). [`nonFinitePredictorNames`](../../R/spec.R) names columns, not rows.
- `setState` and a warm start convert a state's linear coefficients into the constants in force and install
  no values or constants (the builder confirms).
- Design notes that state the moments function's contract: [Role contracts](../design/data-store.md#role-contracts),
  linear-leaves.md, leaf-conversions.md. The landed slice: [leaf-spread-rounding.md](leaf-spread-rounding.md).

Rulings: dec-B725 (one function, three passes, one rows rule, the overflow fix, the corrected mean as every
center, the dead helper deleted; "Use your recommendation for the internal item."), dec-B654 and dec-B655
(the test and its tolerance), dec-B673 (advise only what works), dec-B358 (a constant column centered at its
value exactly), dec-B328 (the mark measures from the center in force), dec-B465 (setters keep a covariate
holding too little), dec-B632 (fallback counts), dec-A283, dec-A286, dec-A288 and dec-A291 (kept calls of the
landed slice; dec-A291's edge fixed here), dec-A287's Mark (the keep warning takes the refusal's words, one
text; the help likewise), dec-B793 (a response or offset whose range overflows is refused at every door, "The
overflow is arithmetic, no sampler can take it"), dec-B172 (an infinite predictor value falls past the end
cuts for splitting), dec-B368 (an infinite weight refused by name).

## Settled in planning

Agent calls by the coordinator, 2026-12-03, on the plan's recommendations; each is listed again under
[Calls made in planning](#calls-made-in-planning) with its alternative.

S1. An infinite value in a leaf covariate is refused, naming the column and the first such row, at every door
that installs values, on every row, in the likelihood or not. The reason is this model's, not lm's: lm takes
an Inf on a row of weight 0 and returns a non-finite fitted value there (c3-lm.R). Here a row out comes back
in through `$setWeights`, `$setActiveRows` (a mask a larger sampler redraws) and an xbart fold, none of which
installs values, so the install is the only place an Inf can be caught; and today such a row already breaks
every fit, not its own (p1-inf.R). The alternative, accepting an Inf on a row out with that row's fit
non-finite as lm's is and refusing at every setter that brings such a row in, adds three doors and a scan on
every mask toggle, a hot path for a larger sampler. The R check runs ahead of the starting sigma, so the
"provide 'sigest'" advice is never given for a leaf covariate.

S2. What breaks fits is refused: a non-finite or non-positive scale, or a non-finite standardized value on a
gathered row ([The invariant](#the-invariant)). This replaces the first draft's range test, which passed
c2-stdoverflow.R's column.

S3. Predicting at an infinite leaf covariate value is left as it is, with a help sentence (Texts).

## Question for the maintainer

Q1. A re-derivation (`$setWeights`, `$setActiveRows`, `$setPredictor` with `updateStandardization = TRUE`)
whose derived constants would leave a gathered row's standardized value not finite. It needs rows in of a
tiny spread beside rows out far away (c2-stdoverflow.R's column, reached by switching rows out).

- (a) Keep the numbers in force for that covariate, under the keep warning, as these setters keep a covariate
  holding too little (dec-B465). The numbers in force are safe: the values have not changed since they passed
  the invariant under them (for `$setPredictor`, the pre-check tests the new values under them and refuses
  where they fail too). Recommended: these setters run inside a larger sampler's loop, and a keep leaves the
  loop running with a prior that holds.
- (b) Refuse the call before anything moves, a new refusal at `$setWeights` and `$setActiveRows`.

The build takes (a) unless the maintainer answers otherwise; (b) swaps the keep for a throw at one site and
adds two doors to the bridge.

## Design

### The moments function

`standardizationMomentsForColumn` keeps its name (three design notes cite it) and becomes the one function. It
takes the column, n and `const LeafRows&` (the plain struct moves from model.hpp to data.hpp, so the rows rule
has one parameter type) and returns a `[[nodiscard]]` struct `{center, scale, reading}`, the reading
`enum class LeafCovariateReading : std::uint8_t { spread, oneValue, noValue, rounding }`.

One predicate reads a row: `rows` null or nonzero, the value not NA, `counts` null or positive. Every pass
uses it; nothing else in data.hpp or model.hpp writes the rule out. Precondition: every observed value is
finite (the invariant's infinite test runs first at every door).

1. Pass 1, over the rows read: the largest magnitude, the total count (the row count without counts),
   whether every value read equals the first. None read: `noValue`, center 0, scale 1. All equal: `oneValue`,
   centered at that value exactly, scale 1 (dec-B358).
2. Pass 2: the exponent `e` that brings the largest magnitude into [0.5, 1) (`std::frexp`); the weighted sum
   of the scaled values `ldexp(z, -e)`, giving the scaled mean `m`.
3. Pass 3: with `d = ldexp(z, -e) - m` at each row's count, `S1 = sum d`, `S2 = sum d^2`, `size = sum
   ldexp(z, -e)^2`. The corrected center is `m + S1 / N`; the sum of squares about it is `S2 - S1^2 / N`,
   exact algebra for the sum about the corrected center. That sum under `leafSpreadTolerance^2 * size`:
   `rounding`, center the corrected one, scale 1. Otherwise `spread`: center `ldexp(m + S1 / N, e)`, scale
   `ldexp(sqrt(SS / (N - 1)), e)` where the total count is above 1 (`countTotalIsAboveOne`), else 1.

The scaling is exact for every value within about 2^1074 of the column's largest, which covers every value
of a column whose largest is normal; a value further below underflows, at no cost, since its square was
already below the sums' rounding. In the normal range the scaling moves no bit; what moves bits is the
corrected center and the sum about it. Every scaled value is below 1 and every deviation below 2, so no pass
overflows; but the scale itself can (S2's two cases), which the invariant catches. A denormal column's scale
is a denormal, good to 2^-1074 absolute.

Deleted: `leafCovariateMoments`, `correctedMean`, `spreadIsRounding`, the counts branch, the recount loop of
`deriveLeafMoments`. Kept: `deviationIsRounding`, for the mark alone (the spread about a stated center,
dec-B328), on `LeafRows` and the same predicate.

### The invariant

`standardizationBreak(column, n, center, scale)` in data.hpp reads every row (every row is gathered),
skipping NA, and returns the first row holding an infinite value, else whether the scale is not finite or not
positive, else the first row whose `(z - center) / scale`, computed as the gather computes it, is not finite;
or none. It is checked once the constants in force are known, however they were fixed:

| door | constants checked | on failure |
|---|---|---|
| creation, every fitting function, derived or supplied from a recorded standardization (F9) | the leaf's own, in `reinitialize` after they are fixed | refused (creation door) |
| xbart fold | the fold's, in its leaf's `reinitialize` | refused (fold door) |
| `$setData`, derive, keep or supply | derived ones computed before anything moves (as `refuseLeafDerivation` does), kept or supplied ones as given | refused before anything moves (setData door) |
| `$setPredictor`, whole or by column, either `updateStandardization` | in the pre-validation loop of `runPredictorTransaction`, on the source column through the loop's scratch: under `FALSE` the numbers in force; under `TRUE` those the re-derivation will take (derived over the rows in, or in force where it keeps) | refused before anything moves (a new setPredictor door) |
| `$setPredictor(forceUpdate = "partial")`, `updatePredictorPerObservationJointly()` | the numbers in force, for the column if it is a leaf covariate, in `updatePredictorPerObservation` and, for every sampler, in the joint function before any session begins, both before the scan permutation is drawn, so the generator does not move | the whole call refused (setPredictor door; the joint function's own). The joint function throws `JointLeafStandardizationError`, a `LeafStandardizationError` carrying the refusing sampler's position, which the bridge's joint entry catches once and words in that sampler's data object |
| re-derivation: `$setWeights`, `$setActiveRows`, and `$setPredictor`'s after its install | the derived ones, in `Sampler::rederiveStandardization` | the covariate keeps its numbers under the keep warning (Q1(a)) |

The joint function reaches each sampler through a new `SamplerBase` virtual,
`refuseLeafCovariateColumn(newColumn, column)`. `LeafStandardizationError` takes a reason in place of
`observed` and `rounding`: one value, no value, rounding, infinite (with its row), overflow (with its row, or
none where the scale itself fails). Its what() string and the Doxygen comments describe the test as a spread
about the center under the tolerance, not "differ by rounding only". `setState` and a warm start install no
constants and take no check.

The R check: one helper, `refuseLeafCovariateInfinite(data, model)` in R/spec.R, finds the first infinite row
of each leaf covariate (from `leafCovariateLabels`) and stops with the text the bridge returns for it from
`leafStandardizationMessage` (a small bridge entry that words without throwing, so the text has one home).
It runs at the head of `resolveSamplerSpec` and of `xbart`, before either reaches any sigma branch, a
`sigest` function included. The engine's check stays the backstop for every other route.

### The mark reads the rows in the likelihood now

`standardizedColumnHasSpread` takes `const LeafRows&` and reads the rows in the likelihood now (positive
weight, kept by the mask, at their counts), every row where fewer than two are in (`tooFewIn`, with
`fallbackCounts`); its local fewer-than-two-positive fallback goes. This is not the derivation's row set where
the derivation fell back on the response (`withResponseFallback`) or the host's `tooFewUnitsIn`, neither of
which the sampler holds at a read-off; the mark says whether data inform the slope, measured from the center
in force (dec-B328), which is a question about the rows in now. The leaves' `standardization()` takes the
`LeafRows`. The sampler, which holds the mask, builds them by one method (`leafRowsFrom` then `withCounts`)
and hands them to every chain call that reads the mark: `replaceData` (the old mark at the old rows, before
the weights, the mask and the trials move, as dec-A291's order requires), `convertLinearForest`,
`rederiveEveryStandardization`, the state writer and the records read-off. A precision weight of 0, a
frequency weight of 0 and a mask of 0 then read alike.

### Texts

- The refusals, by reason (gp reads "a gp leaf", "drop it from gp()", and keeps its lengthscale remedy where
  it applies):
  - infinite: `the leaf covariate "z" holds an infinite value (row 200), which a linear leaf cannot center
    and scale; drop it from linear(), or replace its infinite values`;
  - overflow: `the leaf covariate "z" holds a value (row 200) whose distance from its center, divided by its
    scale, overflows a double; drop it from linear(), or rescale it`, and where the scale itself fails, `...
    holds values whose scale overflows a double; ...`;
  - each prefixed by its door as today ("$setData: ", "$setPredictor: ", "in a fold of xbart, ").
- The keep warning, one text for every keep (dec-A287's Mark, the refusal's words and formula kept): `over
  the rows in the likelihood, the leaf covariate "x2" holds one value, no observed value, values whose spread
  about their center is under 64 times machine precision of their size (||z - center|| < 64 *
  .Machine$double.eps * ||z||), or values a scale taken there cannot standardize, so its center and scale are
  kept as they were (said once per sampler)`; several: `... each of the leaf covariates "x1" and "x2"
  holds ..., so their centers and scales are kept ...`.
- The help: the four sentences of dbartsSampler-class.Rd and the method texts of `setData`, `setWeights` and
  `setPredictor` in R/dbarts.R read "at values whose spread about their center is under 64 times machine
  precision of their size" for "at values that differ by rounding only". dbarts.Rd's leaf.prior and the
  `updateStandardization` entry say a leaf covariate holding an infinite value, or values its scale cannot
  standardize, is refused wherever its values or constants are installed, and that a prediction at an
  infinite value, or one far enough out that its standardized value overflows, is NaN under a linear leaf and
  the prior mean under a gp leaf.
- Design notes, with the code: [Role contracts](../design/data-store.md#role-contracts) (the function returns
  a reading; the invariant), linear-leaves.md (the one helper's contract), leaf-conversions.md (a constant
  column's center unchanged; the mark's rows).
- NEWS: none (linear and gp leaves are new in 1.0-0; dec-A290).
- The board item leaf-standardization-text-fixes says the mark matches "the rows the center and scale read";
  the record at landing says "the rows in the likelihood now".

## What moves

- Fits with a linear or gp leaf over a covariate with spread: the center moves to the corrected mean, by an
  ulp or a few on most columns (p3-center.R) and up to about n machine precision relative. The scale moves by
  about `(mean error / sd)^2 / 2` relative: rounding on ordinary columns, of order one where the spread is
  within a few hundred n machine precision of the size (c5-center.R: 98% at `1000 + 1e-10 * runif`, 1e5
  rows), a defect fixed. Every gathered covariate shifts by a constant per column, which the leaf's intercept
  absorbs. Seeded draws agree to rounding at first and part once a decision falls the other way: other draws
  of the same posterior on ordinary columns, the SHIFTING class. A gp leaf's heuristic lengthscale moves with
  its covariates.
- Defects fixed, the posterior moving for those fits alone: a spread above about 1e154 (scale Inf, leaf term
  zero) or below about 1e-155 (scale imprecise, then the placeholder); the near-rounding column above.
- Refused where they drew NaN: infinite values, and constants that leave a gathered row non-finite.
- The mark: a gp record shows scale NA where it showed 1 (p4-mark.R's case); draws move only through
  dec-A286's one linear case (a supplied placeholder scale, then a conversion), with masked rows in play.
- Unchanged bit for bit: a column of one value, every fit without a linear or gp leaf, the bcf and multinomial
  harnesses, the four reproducibility snapshot files (none uses a linear or gp leaf).

Predicted verdicts, emulated in R doubles before any build (probes/predict-verdicts.R: the old two-pass
moments against the new three-pass ones on each scenario's leaf covariates, as benchmarks/R/equivalence.R
draws them):

| scenario | covariates | center | scale | verdict |
|---|---|---|---|---|
| linear | x1, x4 | x1 moves 1 ulp | same | moves |
| gp | x1 | moves 1 ulp | same | moves |
| wtgp | x1 | same | same | identical |
| leaffactor | a, o | same | same | identical |
| leaffactormixed | a, o (the same data, mixed container) | same | same | identical |

The builder reruns the prediction against the built constants (read off each scenario's sampler) and the
compare must agree with it scenario by scenario; a disagreement stops the re-record.

Baselines (benchmarks/baselines/MANIFEST), on the reference build:

- equivalence-38da480c.rds, 55 scenarios: `--bitwise --strict-coverage` predicted identical on 53, `linear` and `gp`
  differing (the landed result is in the Landing note). Their oracle (P17) is a partition, as zeroweights' and bart2twoforest's were: the two scenarios
  run on the base commit's reference build with the new centers and scales supplied (a data object recording
  them, the creation path that takes supplied constants) reproduce the new draws bit for bit, so the
  constants are all that moved (a benchmarks/R script, leaf-moments-pair.R); and the new constants equal an
  exact reference of each column (R's `mean` and `sd`, a corrected two-pass mean) within an ulp. The z-mode
  compare against 38da480c is run and reported as an adjudication beside it. Re-recorded once, as
  equivalence-a11a2451.rds after the moments commit, the MANIFEST row SHIFTING naming that oracle.
- bcf-equivalence-38da480c.rds (19) and multinomial-equivalence-80b1c8d4.rds (11): identical, no re-record.
- The later commits (the invariant, the mark, the texts) are NEUTRAL: the trio bitwise against the new
  recording, all 55, 19 and 11.

## Constraints

- No change to `inst/include/dbarts/dbarts.h`; the C API hash does not move. A `SamplerBase` virtual is added
  (facade.hpp): `--preclean`.
- Engine code R-agnostic; the bridge holds every text, the R check reading it from the bridge.
- `standardizationMomentsForColumn`, `Sampler::refuseLeafDerivation` and `deviationIsRounding` keep their
  names (cited from design notes and plans); the deleted helpers are cited by no doc link.
- No hot-path change: the moments run at derivation, the invariant at installs and re-derivations, none on a
  mask toggle without `updateStandardization`. No bench-sampler run.
- Out of scope: the forest-basis scale (`setForestBasis`), the response's range (dec-B793, its own item),
  test rows beyond the help sentence.

## Steps

Commits in this order, so the re-record's partition isolates the constants:

1. Moments (SHIFTING). data.hpp: `LeafRows` moved there, the reading enum, the result struct, the one
   function; the three helpers deleted. model.hpp: `deriveLeafMoments` on the reading, the error's reason.
   sampler.hpp: `rederiveStandardization` on the struct. tests/cpp: every call site of the old signature, about
   37 lines in testLeafSpreadRounding, testLinearLeafViews and testMixedColumnStore (test_model.cpp),
   testLeafStandardizationRows, testRederiveStandardization and testDataReplacement (test_state.cpp) and
   testAnchorTotalAtMostOne (test_frequency.cpp); the new moments checks. Then the prediction rerun, the
   trio, the partition oracle, the re-record and its MANIFEST row, in its own commit.
2. The invariant (NEUTRAL for accepted fits). data.hpp `standardizationBreak`; the checks at every door of
   the table; the `SamplerBase` virtual; the bridge's reasons, its setPredictor door and the joint function's
   catch, the wording entry; R's `refuseLeafCovariateInfinite`; tinytest in a new
   inst/tinytest/test-leaf-covariate-range.R.
3. The mark on `LeafRows` (NEUTRAL in every baseline). Its pins in test-leaf-spread-rounding.R.
4. Texts: the keep warning (the six pins in test-leaf-standardization-rows.R take it), the help, the method
   texts, the three design notes.

## Verification

Pins (tinytest unless named):

- Infinite: creation under linear, gp and gp with a stated lengthscale; the Inf on a row of weight 0 and on a
  row the creation mask drops; `-Inf`; with and without `sigest` the refusal text identical, at creation and
  in xbart with a `sigest` function (the R check), and the engine's text identical to the R one (a fit
  reaching the engine through a data object, skipping `resolveSamplerSpec`); an xbart fold; `$setData`
  deriving, keeping and supplying; `$setPredictor` by matrix and by column under both
  `updateStandardization`; `$setPredictor(forceUpdate = "partial")` and
  `updatePredictorPerObservationJointly()`; each refused, with the sampler's next draws equal bit for bit to a
  twin's that never saw the call; NA still accepted.
- Overflow: c2-stdoverflow.R's column (finite range) refused at creation; two values at plus and minus
  1.5e308, and frequency counts 0.5 and 0.5 + 1e-10 over a range of 1e305, refused, not given scale Inf;
  creation from a recorded standardization whose scale breaks a row, refused; `$setPredictor` under
  `updateStandardization = FALSE` moving a value far enough from the center in force, refused; `$setWeights`
  with `updateStandardization = TRUE` switching off the rows that kept c2's far row's standardized value
  finite: the covariate keeps its numbers, the keep warning once (Q1(a)).
- Range: a column times 2^600 and times 2^-600, `sigest` given, draws bit for bit those of the column itself
  (should another creation step prove not exact under the scaling, the pin falls back to the recorded center
  and scale being the column's times 2^600 and 2^-600 exactly); a column at 2^-1070 (denormal) records the
  scale equal to its sd rounded to the denormal grid (computed in R on the column times 2^1074) and a leaf
  term that is not the placeholder.
- Center: a column of 1e5 values `1000 + 1e-10 * runif` centered within 2 ulps of R's `mean()`; a constant
  column still centered at its value exactly; the landed slice's counts pin (counts 1000 and 1 at 1 and 1 +
  1e-13) kept.
- Mark: p4-mark.R's fixture records scale NA under precision weights, as under frequency weights, and under
  `$setActiveRows` dropping the four rows; a gaussian response constant over the rows in (the derivation
  falls back to every row) with the mark reading the rows in now.
- Texts: the keep warning's new words in the six pins; each refusal text by door.
- tests/cpp: the reading and the struct for each case; a column and its 2^600 and 2^-600 multiples equal up to
  the exponent, bit for bit; the scale against an exact reference: values `1000 + k * 2^-40` over a symmetric
  set of integers k, 1e5 rows, whose mean (1000) and sum of squares (`2^-80 * sum k^2`) are exact while the
  sum through the plain total is not (it needs 67 bits), tolerance 2 ulps of center and scale; the rows
  predicate in each pass (rows, NA, count 0); `standardizationBreak` over rows not read and under a supplied
  scale; the mark on `LeafRows`.

Mutants (the reviewer runs each; each must fail a pin):

1. The center through the sum (`S1 / N` dropped).
2. The sum of squares without the `S1^2 / N` term.
3. No scaling (`e = 0`).
4. Counts ignored in pass 2.
5. Counts ignored in pass 3.
6. The infinite test over the rows read only.
7. The `$setPredictor` check skipped under `updateStandardization = FALSE`.
8. The `$setData` check skipped under keep.
9. The check skipped in `updatePredictorPerObservation` (and, separately, in the joint function).
10. The check skipped for supplied constants at creation.
11. The re-derivation's check skipped (the keep under Q1(a) not taken).
12. The R check removed (the without-`sigest` pin then meets the sigma message).
13. The mark given counts only (the rows dropped).

Gates (engine tier, SHIFTING then NEUTRAL): tests/cpp plain and under ASan and UBSan; the full suite at
default ncpu; the reference build (`--preclean --configure-args=--enable-reference-build`): the four
reproducibility files unchanged, the trio `--bitwise --strict-coverage` with the verdicts above after commit 1
and all identical against the new recording after commits 2 to 4, the partition oracle; the exact gates in
quick (the fit's standardization record changes); lint_package, air, rc-codoc, win-drift, doc-freshness,
`mutation-battery.R verify-anchors`. CI on the tip: every per-push workflow, equivalence.yaml and sanitizers
by dispatch.

## Size

About 200 engine lines (data.hpp's moments shrink by about what the invariant adds; the door checks and the
virtual are the rest), 50 bridge, 25 R, 20 help, 15 design notes, 220 tests/cpp (37 call-site lines among
them), 280 tinytest, 60 for the oracle script: about 870. Implementer about a day of agent time, review half
a day.

## Calls made in planning

1. S1, the infinite refusal on every row at every install, for the reason given there; alternative, accept
   it on a row out and refuse at the setters that bring such a row in.
2. S2, the invariant in place of a range test; alternative, the range test, which passes c2-stdoverflow.R's
   column.
3. S3, predict at an infinite or overflowing value left as is with a help sentence; alternatives, refuse the
   row, or read it as missing.
4. The one function keeps the name `standardizationMomentsForColumn`, cited as the leaf model's contract;
   alternative, `leafCovariateMoments` as the name, retiring three design-note cites.
5. It returns a `[[nodiscard]]` struct with a reading and takes `LeafRows`, so `deriveLeafMoments` no longer
   recounts and the rows rule has one parameter type; alternative, out-pointers, a bool and raw
   `rows`/`counts`.
6. The sum of squares in the corrected two-pass form `S2 - S1^2 / N`, three passes as ruled; alternative, a
   fourth pass about the corrected center, the same quantity.
7. The rounding test from the same sums as the scale; `deviationIsRounding` stays for the mark, whose spread
   is about the center in force (dec-B328); alternative, one spread routine for both, measuring the mark from
   the wrong center.
8. The partial and joint updates refused whole, before the permutation is drawn; alternative, declining the
   offending rows alone, a silent partial install.
9. `$setPredictor`'s check thrown from the pre-validation loop, with the constants the call will leave in
   force; alternative, a new `PredictorUpdateResult` value.
10. One R helper ahead of every sigma branch, its text read from the bridge; alternatives, a check inside
    `estimateStartingSigma` (skipped by xbart's `sigest` function) or the text written twice.
11. The mark reads the rows in the likelihood now, every row where fewer than two are in; alternative, the
    derivation's own row set, which the sampler cannot rebuild at a read-off.
12. The partition oracle for the re-record, with the z compare as an adjudication beside it; alternative, the
    z compare and linear-exact.R alone, which P17 counts as adjudication for gp.
13. The moments commit first, then the invariant, the mark and the texts, each NEUTRAL against the new
    recording.
14. Pins of the invariant in a new file, test-leaf-covariate-range.R; the mark and the corrected center in
    test-leaf-spread-rounding.R.
15. No NEWS entry (dec-A290's reason).
16. The scaled-column pin uses 2^600 and 2^-600, whose draws are equal bit for bit, rather than powers of 10.

## Landing note

- The re-recorded baseline. benchmarks/baselines/equivalence-a11a2451.rds, named after the commit that changes
  the draws. `--bitwise --strict-coverage` against equivalence-38da480c.rds: 51 scenarios identical, and
  `linear`, `gp`, `leaffactor` and `leaffactormixed` moved by a center's rounding (the corrected mean differs
  from the plain sum over the count by an ulp or so on those columns; every scale is unchanged; max |z| 0.00).
  The plan predicted `linear` and `gp` alone; the engine reads an ordered factor as 0-based codes, where the
  prediction emulated 1-based codes. The MANIFEST row carries the oracle and the partition. The bcf and
  multinomial recordings (19 and 11) are unchanged and bitwise identical.
- Refusal order. The starting sigma is now estimated after the priors are resolved, so a fit with several
  faults meets them in another order: with an infinite value in a column no leaf takes and `linear("q")`
  naming no column of the data, the base gave the starting sigma's refusal of the infinite predictor, and
  the slice gives the leaf prior's refusal of the unrecognized name. The leaf-name refusal is
  the more useful first message; no ruling covers it.
- A supplied record. Where the data's `standardization` record states a covariate's center and scale and a
  row cannot be gathered under them, the refusal's remedy names the call that takes them from the data
  instead, in place of "rescale it" (dec-A491 call 2): at creation "set the data's 'standardization' record
  to NULL to take its center and scale from the data", at `$setData` "pass updateStandardization = TRUE to
  take its center and scale from the data". A gp sampler holding saved draws, which refuses that call
  (dec-A224), keeps "rescale it" and adds "a sampler with gp leaves that holds saved draws cannot take its
  center and scale from the data again".
- The joint refusal reads R's random seed first. A refused `updatePredictorPerObservationJointly()` takes R's
  stream before the engine refuses, as the single-sampler door (`$setPredictor(forceUpdate = "partial")`) does:
  it creates `.Random.seed` where none exists, and a malformed one raises before the leaf refusal. No draw is
  taken, so a seed that exists comes back unchanged.
- The corrected center is not more accurate on the four equivalence columns it moves: on each of them the
  old center, the plain sum over the count, was the correctly rounded exact mean, and the corrected one,
  equal to R's `mean()` bit for bit, is one unit in the last place from it. The correction buys accuracy on
  ill-conditioned columns only (a large offset beside a small spread, many rows), which the near-constant
  pin in test-leaf-spread-rounding.R holds against exact rational arithmetic.
