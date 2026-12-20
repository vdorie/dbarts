# float32-residual-fused-pass: one row pass for both residual precisions

Status: BUILDING. PLANNED 2026-12-20 on main 37b085667, for dec-B984; amended the same day after its blind critique,
whose eight findings are all taken, and for what the engine abstraction audit will build on this header. The figures
under [What the prototype gives](#what-the-prototype-gives) come from the plan's throwaway prototype, not from the
code as built.

agent: one opus implementer; one opus reviewer who runs the mutants; the blind critique is done.
rng: commit 1 NEUTRAL at both precisions. Commit 2 NEUTRAL at `storage = "double"`; SHIFTING (last digits) at
`storage = "single"`, which has never been released.
window: before engine-abstraction-audit (dec-B985), whose first piece this is; any order against the two
branches under [Overlap](#overlap).
budget: engine about 450 lines added, 620 removed; tests about 350 added, 60 removed; the header's comment and
design notes about 20 changed. About 9 agent hours to build and gate, 2 to review, and the timing session below.

## Goal

A sweep runs the same loops whatever the residual's precision, each written once. Default fits keep their draws
bit for bit and lose no speed. Then double and single are timed on equal terms, and NEWS and the help say what
the timing shows.

## Context

### The cause

Since [commit 34da658b9](https://github.com/vdorie/dbarts/commit/34da658b9badc16078c862fe2cfea13e90f63484), a
double fit updates the residual and sums it by leaf in one pass over the rows
(`fusedRollPass`, which this plan replaces). A single fit still makes two: the update, then each leaf's
rows gathered in scattered order ([`Tree::setNodeAverages`](../../src/bartcore/tree.hpp)). The second pass costs
more than the halved residual saves, except where several chains compete for memory.

Milliseconds a sweep in a chain; 200 trees, 10 predictors, unweighted, timers inside the sweep. Each row's parts
are from its fastest block, so they add up to slightly less than the median. "Moves" is everything the birth,
death and change moves do, their own sums included.

| machine, rows, chains | arm | sweep (median) | update | leaf sums | moves |
|---|---|---|---|---|---|
| x86, 100,000, 1 | main double | 28.2 | 12.7 | with update | 14.6 |
| | main single | 29.6 | 9.5 | 6.3 | 13.1 |
| x86, 100,000, 4 | main double | 35.0 | 16.5 | with update | 17.4 |
| | main single | 36.0 | 11.5 | 8.5 | 14.6 |
| x86, 1,000,000, 1 | main double | 360 | 142 | with update | 201 |
| | main single | 406 | 96 | 117 | 161 |
| x86, 1,000,000, 4 | main double | 946 | 430 | with update | 485 |
| | main single | 892 | 206 | 308 | 328 |
| arm64, 100,000, 1 | main double | 38.8 | 17.5 | with update | 20.6 |
| | main single | 39.5 | 9.1 | 8.7 | 19.9 |
| arm64, 1,000,000, 1 | main double | 386 | 171 | with update | 188 |
| | main single | 396 | 99 | 106 | 173 |

x86 is an i3-14100 (4 cores, gcc 13.3), held alone. arm64 is an M1 Max (Apple clang 21), shared, at loads of 7
to 18. No arm64 figure for 2 or 4 chains was obtained.

### What the prototype gives

Median milliseconds a sweep; the last column is the branch's double over its single.

| machine, rows, chains | main double | branch double | main single | branch single | double / single |
|---|---|---|---|---|---|
| x86, 100,000, 1 | 28.2 | 27.9 | 29.6 | 30.1 | 0.93 |
| x86, 100,000, 4 | 35.0 | 35.5 | 36.0 | 34.6 | 1.03 |
| x86, 1,000,000, 1 | 360 | 357 | 406 | 341 | 1.05 |
| x86, 1,000,000, 2 | 530 | 541 | 511 | 417 | 1.30 |
| x86, 1,000,000, 4 | 946 | 946 | 892 | 685 | 1.38 |
| x86, 100,000, 1, weighted | 52.0 | 37.2 | 43.7 | 37.7 | 0.99 |
| x86, 1,000,000, 1, weighted | 685 | 534 | 845 | 495 | 1.08 |
| arm64, 100,000, 1 | 40.9 | 40.8 | 40.8 | 39.8 | 1.03 |
| arm64, 1,000,000, 1 | 386 | 380 | 386 | 368 | 1.03 |

- **Memory bandwidth still shows up.** From one chain to four at a million rows, the x86 double sweep takes 2.6
  times as long. Single is 1.38 times as fast there, and 1.30 at two chains.
- **At 100,000 rows single gains nothing**, and on gcc x86 with one chain it loses 7 percent. Each value is
  rounded to single for the store and widened again for the sum. In a loop outside the package that is 0.77
  against 0.58 ns a row (gcc) and 0.70 against 0.57 (clang 18). arm64 pays about 0.02.
- **Weighted double fits get 22 to 28 percent faster on gcc**, draws unchanged. gcc leaves today's weighted sum as
  a call for every row of every tree; the helper forces it inline. scratch/hot-loop-audit/suspects.md has this as
  A1 and counts student, logistic, negative binomial and multinomial fits too. Those were not timed here.

### The compiler reason

The comment on [`rollTreeResidual`](../../src/bartcore/chain.hpp) keeps float rolled because clang vectorizes
that form. It does not hold. On arm64 the float update takes 0.458 ns a row rolled and 0.459 unrolled; on x86
0.448 and 0.443 (gcc), 0.491 and 0.390 (clang 18). It was never tested for the combined pass, whose float form
runs at double's speed on arm64 (0.74 against 0.75).

## Decision

For the maintainer:

- **D1. Does the option stay?** Recommended: yes. After this change it is about 1.3 to 1.4 times as fast with two
  or more chains on a million rows (x86), and within a few percent of double elsewhere. If the Ryzen and the
  arm64 four-chain cells both stay under 1.05, the choices are: keep it with a help text that says when it helps,
  or remove it with its instantiation, its refusals and the `xbart` argument. It saves almost no memory: 4 bytes
  a row a chain, beside about 1,600 for the rows' places in 200 trees.
- **D2. The shared level shift at single precision: allowed** (dec-B984). `dbarts.h` documents the refusal, so a
  caller in C sees the change. The reason is recorded in
  [level-shift-capi.md](../design/level-shift-capi.md), call 8, which read "Accepted only where invariance was checked, gaussian
  with normal errors, probit and logistic, one mean forest, double residual storage, no variance forest", with the
  alternative "every family a hook reaches, each added to (a)'s fixture". So it was an unchecked case and not an
  unsound one, and the float engine joins that fixture here. The move changes the leaf values, the total fit and the
  offset, all in double, and the next sweep forms the residual from the total. The chain's own level shift
  ([`drawLevelShift`](../../src/bartcore/chain.hpp)) already runs at single precision.
- **D3. The texts**, after the timing: see [Texts](#texts).

Settled here, each with its alternative:

- **C1. The sums take the stored, rounded value.** A birth compares a leaf's sum, from this pass, with its
  children's sums, read from the store. If the first is unrounded, the errors no longer cancel where residuals
  are tied. A leaf of 1,000,000 rows at 1/3 with sigma 0.1 puts the log ratio off by 0.33, and by 3.3 at
  10,000,000; with both rounded the error is 5e-8 (computed in R). The alternative, summing the unrounded value,
  removes the x86 conversion: 27.1 against 30.1 ms at 100,000 rows and one chain, no gain at a million rows and
  four. Rejected as wrong, not as slow.
- **C2. Two commits**, the refactor first. The alternative, one commit, would hide a moved default draw among
  single's moved ones.
- **C3. Forced inlining in the row pass** (`always_inline`). Without it, clang arm64 ran single at 72 ms a sweep
  instead of 38, and double's combined pass at 0.83 ns a row instead of 0.75. The alternative, trusting the
  compiler's estimate, is also what leaves the weighted call in gcc's code today.
- **C4. The debug check of the forest caches covers float, with its own bound.** The bound is one constant a type,
  beside the contract of the type parameter, and is set from the worst row the tests reach, with a stated margin. The
  alternatives are today's exemption and a bound from the recorded drift
  ([reduced-precision-storage.md](../design/reduced-precision-storage.md)): that one is an average over rows, where
  the check is on the worst row, and over a million sweeps, where the tests run a few hundred, so it would be too
  loose to catch anything.
- **C5. A consumer takes one row, and a pass takes several consumers.** The prototype's consumer took a batch, so
  each one unrolled it again and one did three jobs. The alternative is kept measured, under
  [What each compiler makes of it](#what-each-compiler-makes-of-it).
- **C6. The width belongs to the consumer's type.** For an update it is a choice of speed; for a sum it decides which
  rows are added to which, and so is part of the draws. A consumer whose result depends on it fixes it, and a caller
  never names one. The alternative, a width argument at each call, lets a caller move a draw.

## Every place the two precisions part

| place | today | plan |
|---|---|---|
| [`rollTreeResidual`](../../src/bartcore/chain.hpp), two tests | float rolled, double unrolled | unify: the stated reason fails |
| `fusedRollPass`, [`rollAndSetNodeAveragesFused`](../../src/bartcore/chain.hpp) | float refused | unify: same comment, never measured |
| [`finalizeTotalFits`](../../src/bartcore/chain.hpp) | float rolled | unify: same comment |
| [`computeLeafStats`](../../src/bartcore/tree.hpp), four tests | picks one of eight C kernels | unify: one template, `sumRows` |
| the eight kernels in [moments.c](../../src/misc/moments.c) | four for double, four copies for float | gone: `sumRows` is all eight |
| the unweighted float kernel for a root | adds five values in single before widening | fix: a defect. Its comment and `?dbartsControl` both promise double sums |
| [`growForestFromRoot`](../../src/bartcore/chain.hpp) | updates, then sums the root in a second pass, at both precisions | keep two passes: between them the tree is reset to one leaf, so the rows are summed in place and not by leaf, in the fives `sumRows` fixes. It runs only with `n.grow.sweeps` above 0, and gets the float root fix |
| [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp) | float exempt | unify, its own bound (C4) |
| [`sharedLevelShiftApplies`](../../src/bartcore/chain.hpp) | float refused | unify, if D2 is yes |
| the `static_assert` in [`Chain`](../../src/bartcore/chain.hpp) and [`Forest`](../../src/bartcore/combiner.hpp) | names the two types allowed | keep: it is the type parameter's contract |
| [`createConstantLeafSampler`](../../src/bartcore/facade.hpp) | makes the float engine | keep: the choice has to be made once |
| the refusals of `"single"` in [src/R_interface_bartcore.cpp](../../src/R_interface_bartcore.cpp) and [R/spec.R](../../R/spec.R) | other families, leaves, several forests, `xbart` | keep: there is no float engine for them (dec-B23). `xbart` is board item xbart-storage-single |

After the change no test on the type is left outside the two `static_assert`s; the check's bound (C4) is a constant
that each type supplies.

## What it reaches

- **Single precision**: every fit the float engine serves, a gaussian response with constant leaves. That covers
  unweighted fits, user weights, 0/1 masks and Student-t errors; the last three all take the weighted pass, whose
  weight sums are double.
- **The refactor**: every double fit with constant leaves, the monotone leaf, each forest of a several-forest or
  multinomial fit and the mean forest beside a variance forest included. Linear and gp leaves take the same
  helper at width 1, reading the dense fits.
- **Not reached**: the moves' own row loops; `growForestFromRoot`'s two passes, for the reason in the table; and the
  pair of passes a stale leaf map falls back to, which now uses the same update. All three take `sumRows`.

## The code

A new header, `src/bartcore/rowpass.hpp`, holds one loop and the small pieces it is put together from:

- The loop, `forEachBatch<Width>(n, body)`: `n % Width` single rows, then batches of `Width`. The only unroll is here.
- The pass, `forEachRow<Stored>(n, value, consume...)`. It forms each row's value, rounds it to `Stored`, and hands it
  to each consumer in turn. The type a value is computed in is the value's own; the type it is stored in is the
  pass's parameter. A consumer never sees the unrounded value, which is what enforces C1.
- The value of a row: `ResponseLess{y, held, fit}`, the first tree's residual and also the final total, and
  `ResidualRolled{resid, fit, previousFit}`, a later tree's. `fit` is `GatheredFit` (leaf value through the map) or
  `DenseFit`.
- What is done with it, one row at a time: `StoreRow{out}`, `WarmRows{rows}` (a prefetch), and `AddToLeaf<kind>{...}`.
  `kind` is an enum, `response` or `weightAndResponse`, so that a form without the second weight sum can join.
- `LeafBanks`, which owns the four banks a node's sum is kept in: it alone knows their layout, adds to them and
  totals them.
- `sumRows(z, rows, n, weights)`, the sums of one leaf over the same loop in fives, for either type. It replaces the
  eight C kernels.

In chain.hpp the two passes then differ by what they are handed:

    rollPass(forest, t, y, store);                                             // update
    rollPass(forest, t, y, warm, store, AddToLeaf<LeafSum::response>{...});    // update and sum

`finalizeTotalFits` is one call of `forEachRow`, and `computeLeafStats` one of `sumRows`.

What keeps default draws bit for bit: the expressions and their order are today's; a row's bank is its lane; the
banks combine left to right; and a product is fused with an add where it was and nowhere else. The last holds for the
reference build, for clang, and for x86 without FMA, which is R's default there. gcc's own default fuses across
statements, so on gcc with FMA (arm64, or `-march=native`) forced inlining may move a weighted draw in its last digit.
clang fuses a product with an add of the same expression: in the C kernels that was the `n % 5` first rows of a
weighted sum and no others, and `sumRows` keeps it.

The C kernels carried `restrict` and the new passes do not. An update reads and writes the residual through two
pointers, so the promise would be false; the values of a batch are all formed before any is written, which gives the
compiler what it needs. clang still vectorizes the dense update, with the same bits.

### What each compiler makes of it

Both forms are timed in a loop outside the package, and main against the branch inside whole fits, on clang arm64 and
gcc x86. If per-row consumers lose more than 2 percent, the faster form goes inside the pass and the interface stays
per row. If `sumRows` loses speed on gcc or moves a default bit, the C body stays. The measurements are added here once
both commits are built.

## Overlap

- **approximate-draws-s3**: edits chain.hpp, none of it in these functions; a three-way merge had no conflict here.
- **host-neutral-engine**: does not touch src/bartcore. It moves the refusals of `"single"` to a new file and
  shifts dbarts.h, so whichever lands second places D2's header sentence again.
- **hot-loop-audit**: commit 1 does A1. A3 (skip the second weight sum) would be a third kind of
  `AddToLeaf`. A2 changes the moves, not this pass.

## Constraints

- No default draw moves, at any width, family or weight. No baseline or snapshot is re-recorded.
- No new argument, no new kernel per instruction set, no float engine for another family.
- NEWS and the help wait for the timing (dec-B984).

## Steps

1. **Commit 1, the refactor.** rowpass.hpp, its test, the four functions of chain.hpp and the sums of tree.hpp; seven
   of the eight C kernels go. Two tests on the type stay, in `rollAndSetNodeAveragesFused` and, for the float root,
   in `computeLeafStats`, so single keeps its two passes and its sums. Draws equal main's at both precisions. Comments
   are rewritten with the code.
2. **Commit 2, single joins.** Drop both tests, which takes the last C kernel with them and fixes the float root sum;
   C4; D2 with the sentence in [dbarts.h](../../inst/include/dbarts/dbarts.h) and the passages of
   [level-shift-capi.md](../design/level-shift-capi.md); correct the comment on
   [`fp32Residual`](../../src/bartcore/chain.hpp); the tests; two single-precision scenarios in
   [equivalence.R](../../benchmarks/R/equivalence.R) and a baseline that holds them.
3. **Timing**, below.
4. **Commit 3, the texts**, to what step 3 shows and D3 settles.

## Verification

Engine tier ([Process by risk](README.md#process-by-risk)). For each of commits 1 and 2:

- `cd tests/cpp && make && ./test_bartcore`, plain and under ASAN and UBSAN: exit 0.
- The full tinytest suite, the arm64 snapshots, and the equivalence trio with `--bitwise`: identical.
- The shipped build's draws equal main's, by hash, on clang arm64 and gcc x86, for twelve double fits (gaussian,
  weighted gaussian, probit, logistic, nbinom, multinomial, student, monotone, linear, gp, several forests, variance
  forest) and, in commit 1, for single ones, unweighted and weighted.
- For commit 2, single against double over 40 seeds (sigma, mean fit, test RMSE): no |z| above 4.
- lintr, air, rc-codoc, win-drift, doc-freshness, and `verify-anchors`.
- Commit 2 adds an unweighted and a weighted single fit to the equivalence scenarios, so that single's draws are
  pinned from here on. The old scenarios stay identical.
- Speed: those twelve fits, main against the branch, at 200, 5,000 and 100,000 rows and 75 trees, on clang arm64 and
  gcc x86. Within 2 percent, or faster.

Tests:

- A new file, `tests/cpp/test_rowpass.cpp`, checks the header against loops written out in the test, with no sampler,
  to the bit: what a consumer is called with and in what order, at batches of 1, 4 and 5; both values over both fits;
  the sums by node; `sumRows` in place and through an index. Both types, weighted and not, n of 0 to 11 and 1000 to
  1004. The sampler's own test compares the combined pass with the two passes, which now share this code and so cannot
  catch a fault in it.
- In the same file, the tied case: every value 1/3, held in single, so the sum is n times the stored value; a sum that
  single precision would lose; and the order the banks combine in.
- [`testFusedSuffstatMatchesStock`](../../tests/cpp/test_sampler.cpp) runs for both types, weighted and not, at n of
  1 to 3 and 1000 to 1003.
- [`testFusedSuffstatDeclines`](../../tests/cpp/test_sampler.cpp) now expects the float chain to take the combined
  pass for every tree.
- The shared level shift at float, in [test_level_shift.cpp](../../tests/cpp/test_level_shift.cpp): its orbit, as for
  each family allowed so far, and fit plus offset unchanged; the refusal case goes (D2).

Mutants, each of which must fail the test named:

| mutant | killed by |
|---|---|
| sum the value before rounding | test_rowpass, tied float rows |
| skip the first `n % 4` rows | test_rowpass, the calls |
| drop one bank from the combine | test_rowpass, the sums by node |
| send lane k to bank k + 1 | test_rowpass, the sums by node |
| drop the weight from one lane | test_rowpass, sum w z |
| swap `fit` and `previousFit` in `ResidualRolled` | test_rowpass, a later tree's residual |
| swap the two trees `rollPass` hands it | the debug check of the forest caches, in test_sampler |
| add in single in `sumRows` | test_rowpass, float rows are added in double |
| restore the float exclusion | `testFusedSuffstatDeclines` |
| restore the shared shift's refusal | test_level_shift, the float orbit |

## The timing that decides the texts

Arms: main double, branch double (the control) and branch single, in one session on each machine, their order
rotated each round. A process runs one arm: 30 warm-up sweeps, then three blocks of 10 (of 20 at 100,000 rows),
and its median counts. The data's seed and the sampler's change by round and are the same across the arms. Fits have
75 trees, `bart()`'s default; the cell of a million rows and four chains also runs at 200, to compare with July's
figures. Script: scratch/fp32-pass/time.R, with those two changes.

The smallest difference that changes a text is 5 percent: below it the text says "about the same". The control is
read in each cell: where it is off by more than 2 percent, that cell takes as many rounds again, and is reported as
unsettled if it still is.

The costs and spreads below were measured at 200 trees; at 75 a round costs less than half as much.

| cell | cost of a round, 3 arms, 200 trees (Ryzen / i3 / arm64) | spread between processes in step 1 (x86 / arm64) |
|---|---|---|
| 100,000 rows, 1 chain | 0.4 / 0.2 / 0.3 min | 0.1 to 0.7 % / 1.4 to 2.4 % |
| 100,000 rows, 2 chains | 0.5 / 0.2 / 0.4 | not run |
| 100,000 rows, 4 chains | 0.6 / 0.3 / 0.5 | 0.7 to 1.8 % / not run |
| 1,000,000 rows, 1 chain | 2.8 / 1.6 / 1.7 | 0.1 to 0.9 % / 1.5 to 2.6 % |
| 1,000,000 rows, 2 chains | 3.8 / 2.2 / 2.1 | one process each / not run |
| 1,000,000 rows, 4 chains | 6.3 / 3.8 / 2.5 | 0.2 to 0.5 % / not run |
| 1,000,000 rows, 4 chains, weighted | not run | not run |

- **x86: 5 rounds.** At the largest spread, 1.8 percent, the ratio of two arms has a standard error of 1.1
  percent, so 5 percent is over 4 of them.
- **arm64: 9 rounds**, at 2.6 percent: a standard error of 1.2 percent, so the control will pass 2 percent by chance
  in about one cell of ten.
- **Cost**, were every cell at 200 trees: about 72 minutes on the Ryzen (dbarts-bench, the machine of the July figures; free from about 15:00
  PST on 2026-12-20), 42 on the i3, 68 on the laptop. The Ryzen column is estimated from the i3's cells at about
  1.5 times; the arm64 costs for 2 and 4 chains are guesses.
- The laptop's 4-chain cells need four cores and a machine nobody is using, so they need the maintainer's leave.
  Its 4-chain cells at a million rows need about 8 GB.

## Texts

None is changed until the timing is in. The places: the `storage` items of
[dbartsControl.Rd](../../man/dbartsControl.Rd) and [bart.Rd](../../man/bart.Rd), and the `storage = "single"` sentence
of [NEWS.Rd](../../inst/NEWS.Rd). If the Ryzen agrees with the i3, the help would say:

> "single" keeps it in single precision. With several chains on a million or more observations this can make a fit
> about 1.3 times as fast, depending on the machine. Below about 100,000 observations, or with one chain, expect
> little or no gain.

Today's claim of 10 to 30 percent at a million observations is too high for one chain (3 to 5 percent here) and
about right for several. Two more sentences are wrong now, whatever the timing shows. `"double"` does not give
"bitwise-identical draws to previous versions": the same data and seed give different fits in 0.9-34's `bart2` and
1.0-0's `bart`, the same function renamed. And the "dominant per-sweep gather" is the pass this plan removes.
