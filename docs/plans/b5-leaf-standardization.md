# b5-leaf-standardization: one moments function for a leaf covariate, its range, its infinite values, its texts

Status: planned 2026-12-03, not built. Builds four board items as one engine slice:
leaf-covariate-moments-one-function (dec-B725), leaf-covariate-moments-range, leaf-covariate-infinite-value and
leaf-standardization-text-fixes (dec-A287, dec-A288, dec-A291). Three questions for the maintainer
([Questions for the maintainer](#questions-for-the-maintainer)) gate parts of it; the rest builds as planned.

agent: one opus implementer; one opus reviewer who runs the mutants under Verification.
rng: SHIFTING for fits with a linear or gp leaf (centers and scales move by rounding, see
[What moves](#what-moves)); NEUTRAL, bit for bit, for every other fit.
window: none; linear and gp leaves are new in 1.0-0 (0.9-34 had none), so nothing released changes.
budget: about 550 lines ([Size](#size)); `--preclean` on every install.

## Goal

A linear or gp leaf covariate's center, scale and rounding test come from one moments function, read over
the rows in by one rule, in three passes over values scaled by a power of two, the corrected mean the center
of every column (dec-B725). Its scale is right from the smallest denormal to the largest double. A leaf
covariate holding an infinite value is refused by name at every door that installs one, where today every
fitted value is NaN with no message. The setters' keep warning and the help say what the test tests, and the
placeholder mark reads the rows the center and scale read.

## Context

Premises, run on main for this plan (library scratch/libs/b-1203-small, main at 2118a29de in shipped mode;
data.hpp, model.hpp and the leaf R code are unchanged from there to the base 8c86ba3cf; scripts in
scratch/b5-leaf-std/probes):

- Infinite value (p1-inf.R). 199 uniform values and one Inf in `z`, `linear("z")`, `sigest = 0.3`: 200 of
  200 fitted values NaN, no message; the same under `gp("z")`; the same with the Inf on a row of weight 0,
  outside the likelihood. Without `sigest`: "unable to obtain a starting estimate of sigma: predictor 'z' has
  infinite values; remove them or provide 'sigest'", whose second remedy leads to the NaN fit. A finite fit
  then `$setPredictor` with one Inf in `z`: accepted silently under `updateStandardization = FALSE` and `TRUE`,
  every training fit non-finite after. Predicting at `z = Inf` or `-Inf` (p1b-predict.R): a linear leaf
  draws NaN in every draw; a gp leaf returns its prior mean (the kernel's limit).
- Range (p2-range.R, p2b-range.R). The same uniform column multiplied by a constant: scale relative error
  -1e-16 at 1e153, Inf from 1e154 (the leaf term then reads zero on every row); 4e-12 at 1e-156, 6e-9 at
  1e-158, 3e-4 at 1e-160, and the placeholder 1 from 1e-162 down, a denormal column at 1e-310 included.
- Center (p3-center.R, double sums emulated in R). The corrected mean differs from the mean through the sum
  on 40% of uniform columns of 200 rows, 87% of N(1000, 1) columns of 200, 39% of columns of the integers 1
  to 10, 78% of uniform columns of 5,000; at a million values near 1000 by 1.6e-14 relative.
- Mark (p4-mark.R). A gp leaf stating its lengthscale over a column at 0.3 and `0.1 * 3` on the rows in,
  four rows of weight 0 holding 0.1 to 0.9: records scale 1 under precision weights and NA under frequency
  weights. The rows in are the same; the mark reads the precision weight-0 rows and skips the count-0 ones.
- Texts. The keep warning ([`warnScaleKept`](../../R/bartcore.R)) says "fewer than two values of the leaf
  covariate x that differ by more than rounding are in the likelihood", and the sampler help says "at values
  that differ by rounding only" in four places and the method texts of `setData`, `setWeights` and
  `setPredictor` once each. Both are false of a column the test catches that holds one value apart by more
  than rounding among many equal ones (dec-A288's case): the test is a norm, `||z - center|| < 64 eps ||z||`.

Code as it stands:

- [`standardizationMomentsForColumn`](../../src/bartcore/data.hpp) takes the mean through a plain sum and
  the sd through plain squares, two branches (counts and none), two passes each;
  [`leafCovariateMoments`](../../src/bartcore/data.hpp) wraps it with
  [`correctedMean`](../../src/bartcore/data.hpp) and [`deviationIsRounding`](../../src/bartcore/data.hpp),
  five passes in all; [`spreadIsRounding`](../../src/bartcore/data.hpp) is called by nothing.
  [`deriveLeafMoments`](../../src/bartcore/model.hpp) counts the rows again to word its refusal. The rows
  rule (in the likelihood, observed, positive count) is written out six times.
- The mark: [`standardizedColumnHasSpread`](../../src/bartcore/model.hpp) takes counts only
  (`Chain::frequencyCounts`), with its own fewer-than-two-positive fallback; the rows in are built by
  [`Sampler::leafRowsFrom`](../../src/bartcore/sampler.hpp) and `Sampler::withCounts`, which it never sees.
- Refusals: [`LeafStandardizationError`](../../src/bartcore/model.hpp) carries `observed` and `rounding`;
  the bridge words it in [`leafStandardizationMessage`](../../src/R_interface_bartcore.cpp) at three doors
  (`LeafRefusalDoor`: creation, setData, fold). `$setData` tests before anything moves through
  [`Sampler::refuseLeafDerivation`](../../src/bartcore/sampler.hpp); `$setPredictor` validates new values in
  the pre-validation loop of [`Sampler::runPredictorTransaction`](../../src/bartcore/sampler.hpp) (factor
  codes) and re-derives after the install, where a column holding too little keeps its numbers.
- Design notes that cite the moments function by name as the leaf-model implementer's contract:
  [Role contracts](../design/data-store.md#role-contracts), linear-leaves.md, leaf-conversions.md. The
  landed slice: [leaf-spread-rounding.md](leaf-spread-rounding.md).

Rulings: dec-B725 (one function, three passes, one rows rule, the overflow fix, the corrected mean as every
center, the dead helper deleted; "Use your recommendation for the internal item."), dec-B654 and dec-B655
(the test and its tolerance), dec-B673 (advise only what works), dec-B358 (a constant column centered at its
value exactly), dec-B328 (the mark measures from the center in force), dec-B632 (fallback counts), dec-A283,
dec-A286, dec-A288 and dec-A291 (kept calls of the landed slice; dec-A291's edge fixed here), dec-A287's Mark
(the keep warning takes the refusal's words, one text; the help likewise), dec-B793 (a response or offset
whose range overflows is refused at every door, "The overflow is arithmetic, no sampler can take it"),
dec-B172 (an infinite predictor value falls past the end cuts for splitting), dec-B368 (an infinite weight
refused by name).

## Questions for the maintainer

Q1. A leaf covariate holding an infinite value (board item leaf-covariate-infinite-value).

- (a) Refused, naming the column and the first such row, at every door that installs a training value of a
  leaf covariate: creation (every fitting function, xbart's folds included), `$setData` whatever it does
  with the standardization, and `$setPredictor` whatever `updateStandardization`, whatever row holds it, in
  the likelihood or not, since every row is gathered and an infinite one poisons every fit (p1-inf.R).
  Splitting is not touched: dec-B172 keeps an infinite value usable in splits on a column that is not a
  leaf covariate. Message: `the leaf covariate "z" holds an infinite value (row 200), which a linear leaf
  cannot center and scale; drop it from linear(), or replace its infinite values` (gp: "a gp leaf",
  "drop it from gp()"). lm refuses ("NA/NaN/Inf in 'x'"), as dbarts does an infinite weight (dec-B368).
  Recommended.
- (b) Read an infinite value as missing within the leaf (at the center, as NA is read), splits unchanged;
  silent.
- (c) (b) with a warning, once per sampler.

  Under (a), the order at creation without `sigest`: (i) the R creation path refuses a leaf covariate's
  infinite value before the starting sigma is estimated, in the engine's words, so the advice "provide
  'sigest'" (which does not work for a leaf covariate, dec-B673) is not given; about 5 R lines over the
  existing `nonFinitePredictorNames`, recommended; (ii) as now, the sigma refusal first.

Q2. Finite values whose range overflows (`max - min` is not a finite double, such as 1e308 beside -1e308).
After the power-of-two scaling the center and scale are finite for every finite column, but the standardized
value `(z - center) / scale` overflows on such a column.

- (a) Refused at the doors of Q1(a), its own words: `the leaf covariate "z" holds values whose range
  (max - min) overflows a double, ...; drop it from linear(), or rescale it`. The leaf-covariate sibling of
  dec-B793. Recommended.
- (b) Taken: the standardized value computed on scaled operands at every gather, test gather and
  coefficient conversion; about 40 more lines in code every leaf conversion runs, for a column no data
  holds.
- (c) As now: a NaN or zero leaf term, silent.

Q3. Predicting at an infinite leaf covariate value (outside the board items; found by this plan's probe).
A linear leaf draws NaN for that row (every tree's slope times an infinite value, signs mixed); a gp leaf
returns its prior mean; predict.lm returns plus or minus Inf for the row.

- (a) Leave the draws as they are and say so in the leaf.prior help, one sentence; recommended, since a
  linear function of an infinite value has no finite meaning and refusing the call would refuse every other
  row with it.
- (b) Refuse a test row at an infinite leaf covariate value under a linear leaf.
- (c) Read it as missing, at the center.

The texts of the keep warning and the help, below, are the orchestrator's agent call under dec-A287's Mark;
they are shown here as written so the maintainer sees them, not asked.

## Design

### The moments function

`standardizationMomentsForColumn` keeps its name (three design notes cite it as the contract a leaf model
reads its constants from) and becomes the one function. Signature as now (column, n, center out, scale out,
rows, counts); it returns a reading in place of the bool:

    enum class LeafCovariateReading : std::uint8_t { spread, oneValue, noValue, rounding };

One predicate reads a row: `rows` null or nonzero, the value not NA, `counts` null or positive. Every pass
uses it; nothing else in data.hpp or model.hpp writes the rule out. Precondition: every observed value of
the column is finite (the check below runs first at every door); a finite range is not needed, the sums
being taken on scaled values.

1. Pass 1, over the rows read: the largest magnitude, the total count (the row count without counts),
   whether every value read equals the first. None read: `noValue`, center 0, scale 1. All equal: `oneValue`,
   centered at that value exactly, scale 1 (dec-B358).
2. Pass 2: the exponent `e` that brings the largest magnitude into [0.5, 1) (`std::frexp`); the weighted sum
   of the scaled values `ldexp(z, -e)`, giving the scaled mean `m`.
3. Pass 3: with `d = ldexp(z, -e) - m` at each row's count, `S1 = sum d`, `S2 = sum d^2`, `size = sum
   ldexp(z, -e)^2`. The corrected center is `m + S1 / N`; the sum of squares about it is `S2 - S1^2 / N`
   (the corrected two-pass form, exact algebra for the sum about the corrected center). That sum under
   `leafSpreadTolerance^2 * size`: `rounding`, center the corrected one, scale 1. Otherwise `spread`: center
   `ldexp(m + S1 / N, e)`, scale `ldexp(sqrt(SS / (N - 1)), e)` where the total count is above 1
   (`countTotalIsAboveOne`), else 1.

The scaling is exact, so in the normal range it moves no bit by itself; what moves bits is the corrected
center and the sum of squares about it. Every scaled value is below 1 and every deviation below 2, so no
pass overflows; values near the denormal range are scaled up and keep their bits. The test's answer does not
grow with n (dec-A284's point), the correction being in the center it measures from.

Deleted: `leafCovariateMoments`, `correctedMean`, `spreadIsRounding`, the counts branch, the recount loop of
`deriveLeafMoments`. Kept: `deviationIsRounding`, for the mark alone (the spread about a stated center,
dec-B328), reading rows by the same predicate. `LeafStandardizationError` takes a reason in place of
`observed` and `rounding`: the four readings' three refusals (one value, no value, rounding) plus, under Q1
and Q2, `infinite` and `rangeOverflows` with the first offending row. Its what() string and the Doxygen
comments say "a spread about the center under the rounding tolerance", not "differ by rounding only".

### Infinite values and overflowing ranges (Q1, Q2)

`leafCovariateValuesCheck(column, n)` in data.hpp reads every row (not only the rows in: every row is
gathered), skipping NA, and returns the first row holding an infinite value, or the first row that makes the
running `max - min` overflow, or none. Called:

- by the leaves' `reinitialize` (linear and gp) before the moments, throwing `LeafStandardizationError`:
  creation and xbart folds, through the bridge's existing catch at those doors;
- by a new `Sampler::refuseLeafCovariateValues(x, n)` that `Sampler::setData` calls before anything moves,
  whatever `replacement.standardization` says (keep and supply gather the new values too), beside
  `refuseLeafDerivation`;
- in the pre-validation loop of `runPredictorTransaction`, for a replaced column that is a leaf covariate of
  any forest, read from the source column through the scratch that loop already uses, throwing before
  anything moves. The bridge's two `$setPredictor` entries catch it and word it under a new
  `LeafRefusalDoor::setPredictor` ("$setPredictor: the leaf covariate ...").

Under Q1(a)(i) the R creation path calls `nonFinitePredictorNames` on the leaf covariate columns
(`leafCovariateLabels`) before `estimateStartingSigma` and stops in the engine's words; the engine's check
stays as the backstop for every other route.

### The mark reads the rows in

`standardizedColumnHasSpread` takes `const LeafRows&` in place of the counts and reads the rows it names at
their counts, every row where too few are in (`tooFewIn`, with `fallbackCounts`), so its local
fewer-than-two-positive fallback goes: the derivations' one rule replaces it. The leaves' `standardization()`
takes the `LeafRows`. The sampler, which holds the mask, builds them by the one helper its derivations use
(`leafRowsFrom` then `withCounts`, as `rederiveStandardization` does now, factored into a sampler method) and
hands them to every chain call that reads the mark: `replaceData` (the old mark at the old rows, before the
weights, the mask and the trials move, as dec-A291's order requires), `convertLinearForest`,
`rederiveEveryStandardization`, the state writer and the records read-off. A precision weight of 0, a
frequency weight of 0 and a mask of 0 then read alike.

### Texts

- The keep warning, one covariate: `the leaf covariate "x2" holds one value, no observed value, or values
  whose spread about their center is under 64 times machine precision of their size over the rows in the
  likelihood, so its center and scale are kept as they were (said once per sampler)`; several: `each of the
  leaf covariates "x1" and "x2" holds ..., so their centers and scales are kept ...`. One text for the
  three cases, as dec-A287's Mark rules.
- The help: the four sentences of dbartsSampler-class.Rd and the method texts of `setData`, `setWeights` and
  `setPredictor` in R/dbarts.R read "at values whose spread about their center is under 64 times machine
  precision of their size" for "at values that differ by rounding only". Under Q1(a) and Q2(a), one sentence
  in dbarts.Rd's leaf.prior and one in the `updateStandardization` entry say an infinite value, or values
  whose range overflows, is refused wherever a leaf covariate's values are installed. Under Q3(a), one
  sentence in leaf.prior says a prediction at an infinite value is NaN under a linear leaf and the prior
  mean under a gp leaf.
- NEWS: none (linear and gp leaves are new in 1.0-0; dec-A290).

## Behavior by door

| door | today | after |
|---|---|---|
| creation, xbart fold, infinite value in a leaf covariate, any row | NaN fits, silent (with `sigest`) | refused, column and row named (Q1) |
| `$setData`, any standardization choice, infinite value | NaN fits, silent | refused before anything moves |
| `$setPredictor`, either `updateStandardization`, infinite value | NaN fits, silent | refused before anything moves |
| any of those, finite values whose range overflows | NaN or zero leaf term | refused (Q2) |
| any derivation, spread above about 1e154 | scale Inf, leaf term zero | the column's sd |
| any derivation, spread below about 1e-155 | scale imprecise, then 1 | the column's sd |
| any derivation, a column with spread | center the mean through the sum | the corrected mean |
| placeholder mark, rows out by precision weight or mask | read | skipped, as count 0 is |
| keep warning, help | "differ by (more than) rounding" | the test's own words |

## What moves

- Fits with a linear or gp leaf over a covariate with spread: the center moves to the corrected mean, by an
  ulp or a few on most columns (p3-center.R) and by up to about n machine precision relative in the worst
  case; the scale moves by rounding (the corrected sum of squares). Every training and test covariate
  shifts by a constant per column of about that size over the scale, which the leaf's intercept absorbs; the
  posterior moves by nothing measurable. Seeded draws agree to rounding at first and part once a decision
  falls the other way, after which they are other draws of the same posterior: the SHIFTING class. A gp
  leaf's heuristic lengthscale moves by rounding with them.
- Fits whose leaf covariate's spread is above about 1e154 or below about 1e-155: the scale becomes the
  column's sd, so the leaf term is present where it read zero or noise. Defects; no baseline or snapshot
  holds such a column.
- Infinite values and overflowing ranges: refused where they drew NaN.
- The mark: a gp record shows scale NA where it showed 1 (p4-mark.R's case); draws move only through
  dec-A286's one linear case (a supplied placeholder scale, then a conversion), with masked rows in play.
- Unchanged bit for bit: a column of one value (centered at its value exactly, as before), every fit
  without a linear or gp leaf, the bcf and multinomial harnesses, the four reproducibility snapshot files
  (none uses a linear or gp leaf).

Baselines (benchmarks/baselines/MANIFEST), expected verdicts on the reference build:

- equivalence-38da480c.rds, 55 scenarios: `--bitwise --strict-coverage` identical on the 50 without a leaf
  covariate; `linear`, `gp`, `wtgp`, `leaffactor` and `leaffactormixed` identical only where no center or
  scale moved (the ordered-factor codes may keep theirs), the rest differing. Those pass the statistical
  compare against 38da480c (no |z| over the bound) and are re-recorded once, as equivalence-<sha>.rds, the
  MANIFEST row SHIFTING, naming its oracle: linear-exact.R in quick and the z-mode compare.
- bcf-equivalence-38da480c.rds (19) and multinomial-equivalence-80b1c8d4.rds (11): identical, no re-record.

## Constraints

- No change to `inst/include/dbarts/dbarts.h`; the C API hash does not move.
- Engine code R-agnostic; the bridge words every refusal.
- `standardizationMomentsForColumn`, `Sampler::refuseLeafDerivation` and `deviationIsRounding` keep their
  names (cited from design notes and plans); the deleted helpers are cited by no doc link.
- No hot-path change: the moments run at derivation only, the check at installs only. No bench-sampler run.
- Out of scope: the forest-basis scale (`setForestBasis`), the response's range (dec-B793, its own item),
  test rows beyond Q3's help sentence.

## Steps

1. data.hpp: the reading enum, the one moments function, `leafCovariateValuesCheck`, the row predicate;
   delete the three helpers. model.hpp: `LeafStandardizationError`'s reason, `deriveLeafMoments` on the
   reading, the leaves' `reinitialize` calling the check, `standardizedColumnHasSpread` and
   `standardization()` on `LeafRows`. tests/cpp: testLeafSpreadRounding and testLeafStandardizationRows
   rewritten onto the reading; the new checks below.
2. sampler.hpp and chain.hpp: the rows builder as a sampler method; the rows handed to the mark's callers;
   `refuseLeafCovariateValues` in `setData`; the check in `runPredictorTransaction`. facade.hpp if a virtual
   moves (then `--preclean` is mandatory, as always).
3. Bridge: the message by reason, the `setPredictor` door and its catches. R: the keep warning; under
   Q1(a)(i) the creation check.
4. Help (dbartsSampler-class.Rd, dbarts.Rd leaf.prior, the R/dbarts.R method texts); tinytest pins in a new
   inst/tinytest/test-leaf-covariate-range.R and in test-leaf-spread-rounding.R; the six keep-warning pins
   in test-leaf-standardization-rows.R take the new text.
5. Gates, the baseline re-record and its MANIFEST row, in a separate commit.

## Verification

Pins (tinytest unless named):

- Infinite: creation under linear, gp and gp with a stated lengthscale, with `sigest`, refused with the
  message; without `sigest`, the leaf refusal (Q1(a)(i)); the Inf on a row of weight 0 and on a row the
  creation mask drops, refused; `-Inf` likewise; an xbart fold; `$setData` deriving, keeping and supplying,
  and `$setPredictor` by matrix and by column under both `updateStandardization`, each refused with the
  sampler's next draws equal to a twin's that never saw the call; NA still accepted.
- Range: a column times 2^600 and times 2^-600, `sigest` given, draws bit for bit those of the column
  itself (the scaling is exact, so the standardized values are the same bits; should another creation step
  prove not exact under the scaling, the pin falls back to the recorded center and scale being the column's
  times 2^600 and 2^-600 exactly); a column at 2^-1070
  (denormal) runs with a finite positive scale; c(1e308, -1e308, ...) refused (Q2(a)).
- Center: a column of 1e5 values `1000 + 1e-10 * runif` centered within 2 ulps of R's `mean()` (a
  long-double corrected mean); a constant column still centered at its value exactly; the counts pin of
  the landed slice (counts 1000 and 1 at 1 and 1 + 1e-13) kept.
- Mark: p4-mark.R's fixture records scale NA under precision weights, as under frequency weights, and
  under `$setActiveRows` dropping the four rows.
- Texts: the keep warning's new words in the six pins; the refusal texts by door.
- tests/cpp: the reading for each case; moments of a column and of its 2^600 and 2^-600 multiples equal up to the
  exponent; the scale against a long-double two-pass reference on `1000 + 1e-10 * u`; the rows predicate
  in each pass (rows, NA, count 0); the check over rows not read; the mark on `LeafRows`.

Mutants (the reviewer runs each; each must fail a pin):

1. The center through the sum (`S1 / N` dropped).
2. The sum of squares without the `S1^2 / N` term.
3. No scaling (`e = 0`).
4. Counts ignored in pass 3.
5. The infinite check over the rows read only.
6. The `$setPredictor` check skipped under `updateStandardization = FALSE`.
7. The `$setData` check skipped under keep.
8. The mark given counts only (the rows dropped).

Gates (engine tier, SHIFTING): tests/cpp plain and under ASan and UBSan; the full suite at default ncpu;
the reference build (`--preclean --configure-args=--enable-reference-build`): the four reproducibility
files unchanged, the trio `--bitwise --strict-coverage` with the verdicts above, the statistical compare of
the moved scenarios, the re-record; the exact gates in quick (the fit's standardization record changes);
lint_package, air, rc-codoc, win-drift, doc-freshness, `mutation-battery.R verify-anchors`. CI on the tip:
every per-push workflow, equivalence.yaml and sanitizers by dispatch.

## Size

About 120 engine lines changed (data.hpp's functions shrink by about as much as the check adds), 30 bridge,
10 to 15 R, 15 help, 150 tests/cpp, 200 tinytest. Implementer about half a day of agent time, review a
few hours; plan budget held (2 hours).

## Calls made in planning

1. The one function keeps the name `standardizationMomentsForColumn`, cited as the leaf model's contract;
   the alternative, `leafCovariateMoments` as the name, retires three design-note cites.
2. The sum of squares in the corrected two-pass form `S2 - S1^2 / N`, so the function is three passes as
   ruled; the alternative, a fourth pass about the corrected center, is the same quantity at one more pass.
3. The rounding test from the same sums as the scale; the alternative kept `deviationIsRounding` there too,
   a second spread computation of one quantity. `deviationIsRounding` stays for the mark, whose spread is
   about the center in force (dec-B328), a different quantity.
4. The function returns a reading enum, so `deriveLeafMoments` no longer recounts the rows to word the
   refusal; the alternative kept the bool and the sixth copy of the rows rule.
5. The infinite and range check is separate from the moments and reads every row, since every row is
   gathered (p1-inf.R's weight-0 row); the alternative, inside the moments, reads only the rows in.
6. The `$setPredictor` refusal thrown from the pre-validation loop before anything moves, as `$setData`'s
   is; the alternative, a new `PredictorUpdateResult` value.
7. The mark takes `LeafRows` from the sampler, which holds the mask; the alternative, a copy of the mask
   in each chain.
8. Pins of infinite values and ranges in a new file, test-leaf-covariate-range.R; the mark and the corrected
   center in test-leaf-spread-rounding.R.
9. No NEWS entry (dec-A290's reason).
10. The scaled column pin uses 2^600 and 2^-600, whose draws are equal bit for bit, rather than powers of 10, which are equal
    only to rounding.
