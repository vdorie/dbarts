# float32-residual-fused-pass: one row pass for both residual precisions

Status: LANDED 2026-12-22 (dec-B984, dec-A629; [Landing](#landing)): built, reviewed in three rounds, timed, the texts
written. PLANNED 2026-12-20 on main 37b085667; amended the same day after its blind critique, whose eight findings
are all taken, and for what the engine abstraction audit will build on this header. The figures under
[What the prototype gives](#what-the-prototype-gives) come from the plan's throwaway prototype, not from the code as
built.

agent: one opus implementer; one opus reviewer who runs the mutants; the blind critique is done.
rng: commit 1 NEUTRAL at both precisions. Commit 2 NEUTRAL at `storage = "double"`; SHIFTING (last digits) at
`storage = "single"`, which has never been released.
window: before engine-abstraction-audit (dec-B985), whose first piece this is; any order against the two
branches under [Overlap](#overlap).
budget: engine about 450 lines added, 620 removed; tests about 350 added, 60 removed; the header's comment and
design notes about 20 changed (as built: engine 518 added, 637 removed; tests 400 and 75). About 9 agent hours to build and gate, 2 to review, and the timing session below.

## Goal

A sweep runs the same loops whatever the residual's precision, each written once. Default fits keep their draws
bit for bit and lose no speed. Then double and single are timed on equal terms, and NEWS and the help say what
the timing shows.

## Context

### The cause

Since [commit 34da658b9](https://github.com/vdorie/dbarts/commit/34da658b9badc16078c862fe2cfea13e90f63484), a
double fit updates the residual and sums it by leaf in one pass over the rows
(`fusedRollPass`, which this plan replaces). A single fit still makes two: the update, then each leaf's
rows gathered in scattered order (retired: [`Tree::setNodeAverages`](../../src/bartcore/tree.hpp)). The second pass costs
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
  or more chains on a million rows (x86, the prototype). With one chain, as built, it is 7 to 17 percent slower
  than main's single at 5,000 rows on both machines, 5 to 8 percent at 20,000 but for weighted fits on arm64 (12
  faster), and within 4 percent or faster at 200 and 100,000 rows; on two passes it would be main's speed
  ([Two passes against the combined pass](#two-passes-against-the-combined-pass)). C9 takes 4.5 percent more off
  the combined pass's unweighted single at 5,000 rows on arm64. If the Ryzen and the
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
- **C7. A node's sums of one kind share a slot.** `LeafBanks` takes the kind as its parameter, and a weighted bank
  holds w z and w side by side. The alternative, one bank object a sum, made gcc find the slot twice a row: per-row
  consumers then lost 5 percent to the prototype on the weighted double pass (gcc x86). Sharing the slot makes that
  pass faster than today's on all three compilers, with the same bits.
- **C8. No switch on the row count.** Below about 20,000 rows two passes beat the combined one, at both precisions
  and on both machines (below). A switch would move double's default draws below it, and the crossing differs by
  machine and precision; for single it reaches 100,000 rows on x86. The alternative is a threshold a precision, which
  no measurement here fixes for both machines.
- **C9. On arm64 the unweighted sums run in registers.** There an add into a node's bank waits on the last add into
  it ([Two passes against the combined pass](#two-passes-against-the-combined-pass)). `LeafRuns` carries each lane's run of rows in one node in a
  register and writes it to the node's slot as the lane leaves: the same adds in the same order, so the same bits.
  Whole fits on arm64, one chain, 75 trees, against the banks, at 200, 5,000, 20,000 and 100,000 rows: unweighted
  double -2.8, -7.8, -6.8 and -5.8 percent, unweighted single -1.8, -4.5, -4.3 and -2.9; weighted double +5.0 to
  +8.2 and weighted single +6.5 to +13.7, so weighted sums keep the banks. `gathersInRuns` is the one place a platform
  chooses, and test_rowpass checks both forms on every machine. Elsewhere the banks stay: on x86 the runs are four
  times slower in the loop outside the package, and the x86 object code is unchanged. The alternative, one form
  everywhere, gives up 2 to 8 percent of arm64's unweighted fits.

## Every place the two precisions part

| place | today | plan |
|---|---|---|
| [`rollTreeResidual`](../../src/bartcore/chain.hpp), two tests | float rolled, double unrolled | unify: the stated reason fails |
| `fusedRollPass`, retired: [`rollAndSetNodeAveragesFused`](../../src/bartcore/chain.hpp) | float refused | unify: same comment, never measured |
| [`finalizeTotalFits`](../../src/bartcore/chain.hpp) | float rolled | unify: same comment |
| retired: [`computeLeafStats`](../../src/bartcore/tree.hpp), four tests | picks one of eight C kernels | unify: one template, `sumRows` |
| the eight kernels in [moments.c](../../src/misc/moments.c) | four for double, four copies for float | gone: `sumRows` is all eight |
| the unweighted float kernel for a root | adds five values in single before widening | fix: a defect. Its comment and `?dbartsControl` both promise double sums |
| [`growForestFromRoot`](../../src/bartcore/chain.hpp) | updates, then sums the root in a second pass, at both precisions | keep two passes: between them the tree is reset to one leaf, so the rows are summed in place and not by leaf, in the fives `sumRows` fixes. It runs only with `n.grow.sweeps` above 0, and gets the float root fix |
| [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp) | float exempt | unify, its own bound (C4) |
| [`sharedLevelShiftApplies`](../../src/bartcore/chain.hpp) | float refused | unify, if D2 is yes |
| the `static_assert` in [`Chain`](../../src/bartcore/chain.hpp) and [`Forest`](../../src/bartcore/combiner.hpp) | names the two types allowed | keep: it is the type parameter's contract |
| retired: [`createConstantLeafSampler`](../../src/bartcore/factory.hpp) | makes the float engine | keep: the choice has to be made once |
| the refusals of `"single"` in [src/R_interface_bartcore.cpp](../../src/R_interface_bartcore.cpp) and [R/spec.R](../../R/spec.R) | other families, leaves, several forests, `xbart` | keep: there is no float engine for them (dec-B23). `xbart` is board item xbart-storage-single |

After the change no test on the type is left outside the two `static_assert`s; the check's bound (C4) is a constant
that each type supplies.

## What it reaches

- **Single precision**: every fit the float engine serves, a gaussian response with constant leaves. That covers
  unweighted fits, user weights, 0/1 masks and Student-t errors; the last three all take the weighted pass, whose
  weight sums are double.
- **The refactor**: every double fit with constant leaves, the monotone leaf, each forest of a several-forest or
  multinomial fit and the mean forest beside a variance forest included. Linear and gp leaves take the same
  update, reading the dense fits.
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
- `LeafBanks<kind>`, which owns the four banks a node's sums are kept in: it alone knows their layout, adds to them
  and totals them. A bank holds a node's sums of the kind side by side in one slot, so a weighted row finds its slot
  once (C7).
- `sumRows(z, rows, n, weights)`, the sums of one leaf over the same loop in fives, for either type. It replaces the
  eight C kernels.
- `RowWeights<kind>`, the rows' weights for the weighted kind and nothing for the other, taken by both `AddToLeaf` and
  `sumRows`; `withRowWeights` is the one place a null weight pointer stands for unit weights.
- `LeafRuns<kind>`, the same sums gathered with each lane's run in one node held apart and written to the banks as
  the lane leaves the node (C9). `gathersInRuns<kind>` picks the form for a platform, `gatherInBanks` runs a pass
  over it, and `AddToLeaf<kind, Sums>` adds to either.

In chain.hpp the two passes then differ by what they are handed:

    rollPass(forest, t, y, fit, store);                                        // update
    rollPass(forest, t, y, fit, warm, store, AddToLeaf<LeafSum::response>{fit.leafOf, ...});  // update and sum

The combined pass takes tree t's fit once and hands its leaf map to the sums. Read twice, the map's address left gcc
loading every row's leaf twice.

`finalizeTotalFits` is one call of `forEachRow`, and `computeLeafStats` one of `sumRows`.

What keeps default draws bit for bit: the expressions and their order are today's; a row's bank is its lane; the
banks combine left to right; and a product is fused with an add where it was and nowhere else. The last holds for the
reference build, for clang, and for x86 without FMA, which is R's default there. gcc's own default fuses across
statements, so on gcc with FMA (arm64, or `-march=native`) forced inlining may move a weighted draw in its last digit.
clang fuses a product with an add of the same expression: in the C kernels that was the `n % 5` first rows of a
weighted sum and no others, and `sumRows` keeps it. Where clang's vectorizer takes that loop it forms the products
apart, a choice made in each copy of the code; turning the vectorizer off there moves 13 of the 57 equivalence
scenarios, so the code leaves the choice to the compiler, as the C kernels did.

The C kernels carried `restrict` and the new passes do not. An update reads and writes the residual through two
pointers, so the promise would be false; the values of a batch are all formed before any is written, which gives the
compiler what it needs. clang still vectorizes the dense update, with the same bits.

### What each compiler makes of it

Measured on the code as built: Apple clang 21 on the M1 Max (arm64), and gcc 13.3 and clang 18 on the i3-14100
(x86), each with R's flags and `-DNDEBUG`.

**In a loop outside the package** (scratch/fp32-build/shape2/micro.cpp, its output in scratch/fp32-build/logs and
scratch/fp32-build/box): 5,003 rows, 40 trees of 8 leaves, ns a row, the best of 60 runs. "Main" is today's loop;
"prototype" the consumer that takes a whole batch; "a bank a sum" the per-row consumers with one bank object for each
sum; "slot" the per-row consumers with the slot layout (C7). All four give the same bits.

| pass | compiler | main | prototype | a bank a sum | slot |
|---|---|---|---|---|---|
| double | clang arm64 | 0.692 | 0.688 | 0.695 | 0.694 |
| | gcc x86 | 0.584 | 0.582 | 0.588 | 0.584 |
| | clang x86 | 0.550 | 0.556 | 0.556 | 0.560 |
| double, weighted | clang arm64 | 1.010 | 1.009 | 1.017 | 0.867 |
| | gcc x86 | 0.866 | 0.837 | 0.881 | 0.754 |
| | clang x86 | 0.768 | 0.793 | 0.829 | 0.657 |
| single | clang arm64 | | 0.706 | 0.720 | 0.720 |
| | gcc x86 | | 0.763 | 0.762 | 0.762 |
| | clang x86 | | 0.692 | 0.721 | 0.702 |
| single, weighted | clang arm64 | | 0.987 | 1.012 | 0.885 |
| | gcc x86 | | 0.955 | 0.975 | 1.002 |
| | clang x86 | | 0.912 | 0.907 | 0.929 |

- Per-row consumers with a bank object a sum lost 5 percent to the prototype on gcc's weighted double pass: gcc
  found the slot twice, once for each object. The slot layout (C7) removes that and is the fastest form there on all
  three compilers. The one cell it loses, single weighted on gcc, is 5 percent behind the prototype, cause not
  found; whole fits (below) are the measure.
- `sumRows` against the eight C kernels: the same bits for seven, at the same speed on all three compilers, within a
  percent (gcc: in place 0.134 against 0.133 ns a row, indexed 0.335 against 0.334, weighted 0.225 against 0.224,
  indexed weighted 0.906 against 0.906). The eighth is the float root, which now sums in double.
- The update alone, the two-pass path, is level with today's or faster on all three compilers (clang x86, float:
  0.385 against 0.485 ns a row). The dense update of linear and gp leaves is faster on
  gcc (0.222 against 0.342) and slower on clang (arm64 0.256 against 0.220; x86 0.428 against 0.205), a small part of
  those fits.
- In the package, gcc's plain combined loop is 60 instructions a batch of four against main's 56: six register copies
  of the batch's values, which whole fits do not show. Until the pass read the leaf map once for the fit and the
  sums, gcc also loaded each row's leaf twice, which cost 2 to 4 percent on plain fits.

**Whole fits**, 75 trees, one chain and thread, ms a sweep, three processes alternating the arms with the seed
changing by process (four for nbinom on x86); percent against main, a minus faster. The draws of all twelve equal
main's by hash on both machines (scratch/fp32-build/logs/draws-arm64-v5.txt, scratch/fp32-build/box/draws-x86-c5.txt).

| family | gcc x86: 200 / 5,000 / 100,000 rows | arm 1 on gcc x86 | clang arm64 |
|---|---|---|---|
| gaussian | +0.1 / -0.7 / +0.3 | +0.1 / -1.0 / -0.9 | +0.1 / -0.4 / -0.3 |
| weighted gaussian | -18.3 / -33.8 / -31.4 | -18.9 / -30.8 / -27.7 | -3.1 / -6.3 / -6.2 |
| probit | +0.2 / -2.2 / -0.2 | -0.0 / -2.5 / -0.5 | +0.1 / -0.3 / -0.3 |
| logistic | -13.3 / -18.1 / -14.4 | -12.4 / -16.2 / -14.2 | -1.6 / -3.0 / -1.8 |
| nbinom | -6.9 / -8.3 / -7.4 | -6.5 / -7.8 / -6.6 | -0.6 / -1.3 / -0.9 |
| multinomial | -12.4 / -17.3 / -15.2 | -11.8 / -15.6 / -13.7 | -1.2 / -2.1 / -2.8 |
| student | -17.7 / -25.4 / -24.4 | -16.8 / -24.0 / -21.2 | -2.3 / -4.5 / -4.9 |
| monotone | +0.9 / -0.4 / -0.1 | +0.2 / -0.6 / -1.3 | +0.1 / -0.3 / -0.2 |
| linear | -1.4 / -1.6 / -1.4 | -1.0 / +0.2 / -0.1 | -0.2 / -0.1 / -0.1 |
| gp | -0.4 / -5.3 / - | -1.7 / -0.4 / - | +0.0 / -0.1 / - |
| several forests | -21.3 / -32.4 / -29.7 | -20.1 / -30.2 / -26.5 | -3.6 / -6.2 / -5.9 |
| variance forest | -11.0 / -14.4 / -12.4 | -10.5 / -12.8 / -11.3 | -1.5 / -2.7 / -2.6 |

- On gcc the branch buys as much as the hot-loop audit's arm 1, which removes the same call another way, and a
  little more for student, logistic and multinomial fits: the weighted pass now also finds its slot once (C7).
- clang on arm64 already inlined the weighted call on main, so its gains are smaller. Arm 1 buys nothing there
  (student +3.4 / +4.5 / +2.1 percent, scratch/fp32-build/t/lap1.csv).
- Linear leaves timed 2.5 to 7 percent slower on arm64 at commit 2 with an instruction-identical sum
  (accumulateNodeStatistics), as do two of the loop audit's arms that do not touch it: code placement. At
  9e95d5522 they are level.

### Two passes against the combined pass

The same fits with the combined pass turned off, so that every tree updates and then sums by leaf, one chain:

| fit | machine | 200 | 5,000 | 20,000 | 100,000 rows |
|---|---|---|---|---|---|
| double, the combined pass against main | gcc x86 | -0.5 | -2.5 | +0.1 | -0.8 |
| double, two passes against main | gcc x86 | +1.3 | -4.2 | +6.3 | +15.8 |
| weighted double, combined | gcc x86 | -19.8 | -33.9 | -34.1 | -32.0 |
| weighted double, two passes | gcc x86 | -20.9 | -36.3 | -29.3 | -9.1 |
| single, combined | gcc x86 | -0.0 | +10.5 | +5.4 | -0.3 |
| single, two passes | gcc x86 | -0.3 | -0.2 | -0.6 | -0.6 |
| weighted single, combined | gcc x86 | +3.6 | +16.9 | +7.1 | -5.3 |
| weighted single, two passes | gcc x86 | -0.7 | -0.8 | -1.1 | +0.5 |
| double, the combined pass against main | clang arm64 | +0.0 | -0.3 | -0.3 | +0.0 |
| double, two passes against main | clang arm64 | -1.0 | -9.3 | +0.8 | +12.5 |
| weighted double, combined | clang arm64 | -2.6 | -7.0 | -6.3 | -7.7 |
| weighted double, two passes | clang arm64 | -2.6 | -10.8 | +14.4 | +16.9 |
| single, combined | clang arm64 | +1.8 | +12.1 | +8.3 | -3.1 |
| single, two passes | clang arm64 | +0.3 | -0.1 | +0.2 | +0.1 |
| weighted single, combined | clang arm64 | +1.9 | +7.4 | -11.6 | -15.4 |
| weighted single, two passes | clang arm64 | +1.3 | +0.4 | -0.2 | -0.2 |

Main's single takes two passes, so a branch single on two passes is main's speed. At 5,000 rows the combined pass
loses to two passes at both precisions on both machines, by 2 to 9 percent at double and 7 to 17 at single; from
20,000 rows on it wins at double, by up to 25 percent, while single gains only weighted on arm64 and at 100,000
rows. Why, measured on one tree's pass outside the package, the leaf counts a sweep sees, 5,000 rows (gcc 13.3 and
clang 18 on x86, Apple clang on arm64):

- x86, single: the combined loop runs out of the two vector ports that carry the adds, the conversions and the
  shuffles. It forms four rows' values together, stores them as floats, then takes each value back out of the
  register and widens it to double for its node's sum; two passes widen as they load, with no shuffle. llvm-mca
  (Alder Lake) puts 14.5 operations a batch of four on each of those ports for the single loop and 9.6 for double
  (gcc), and the loop's measured time is its throughput: 0.76 against 0.61 ns a row for two passes. Double has no
  such step, and its combined pass is as fast as two passes or faster (0.58 against 0.61).
- arm64: an add into a node's bank waits on the last add into it, one batch earlier. Summing each lane in a register
  whatever its node, which no draw allows, takes the double pass from 0.83 to 0.54 ns a row, and moving each add off
  the slot its lane last wrote, to 0.67, two passes' speed (0.66). On x86 moving the adds does not help (0.67
  against 0.58), so there the wait is not what limits the loop.

No change inside the pass that keeps double's draws wins on both machines. Carrying a lane's run in one node in a
register, with the same bits, gives arm64 double two passes' speed, but is slower weighted and four times slower on
gcc x86 at a sweep's leaf counts; C9 takes it on arm64 for unweighted sums alone. Widening the batch to double before the store, forming 32 or 128 rows into a buffer
before the sums, and gcc without its straight-line vectorizer each lose somewhere. C8 keeps one pass for both
precisions and leaves the choice for single to the timing below, which has the two-pass arm.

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
   As built, the scenarios and their baseline are a commit of their own, since the scenario count is checked
   against the docs, and two commits follow that change no draw: the slot layout (C7), and the combined pass reading
   the leaf map once.
3. **Timing**, below.
4. **The texts**, a last commit, to what step 3 shows and D3 settles.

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
  the sums by node, gathered in the banks and in runs, over leaves drawn row by row and in runs that start in node
  0; `sumRows` in place and through an index, its terms with full mantissas over 24 binades and
  weights no power of two; the root summed in row order whatever its index holds. Both types, weighted and not, n of 0
  to 11 and 1000 to 1004. The sampler's own test compares the combined pass with the two passes, which now share this code and so cannot
  catch a fault in it.
- In the same file, the tied case: every value 1/3, held in single, so the sum is n times the stored value; a sum that
  single precision would lose; and the order the banks combine in.
- [`testFusedSuffstatMatchesStock`](../../tests/cpp/test_sampler.cpp) runs for both types, weighted and not, at n of
  1 to 3 and 1000 to 1003.
- retired: [`testFusedSuffstatDeclines`](../../tests/cpp/test_sampler.cpp) now expects the float chain to take the combined
  pass for every tree.
- The shared level shift at float, in [test_level_shift.cpp](../../tests/cpp/test_level_shift.cpp): its orbit, as for
  each family allowed so far, and fit plus offset unchanged; the refusal case goes (D2).

Mutants, each of which must fail the test named:

| mutant | killed by (failed checks) |
|---|---|
| sum the value before rounding | test_rowpass, float sums by node (131) |
| skip the first `n % 4` rows | test_rowpass, the residuals and the calls (1391) |
| drop bank 3 from the combine | test_rowpass, the sums by node (315) |
| combine the banks right to left | test_rowpass, the sums by node (123) |
| send lane k to bank k + 1, unweighted | test_rowpass, sum z by node (12) |
| send lane k to bank k + 1, weighted | test_rowpass, the sums by node (47) |
| swap a weighted slot's two sums | test_rowpass, the sums by node (130) |
| drop the weight from lane 2 | test_rowpass, sum w z by node (104) |
| swap `fit` and `previousFit` in `ResidualRolled` | test_rowpass, a later tree's residual (64) |
| the first residual forgets the fit | test_rowpass, the residuals and the total (512) |
| add in single in `sumRows` | test_rowpass, `sumRows` (437) |
| `sumRows` in fours | test_rowpass, `sumRows` (395) |
| sum a five's weights right to left | test_rowpass, weighted `sumRows` (100) |
| fuse a five's products with their adds | test_rowpass, weighted `sumRows` (138) |
| sum a root through its indices | test_rowpass, the root sums in row order (4) |
| runs: a lane that stays in its node takes the slot's value | test_rowpass, the sums by node in runs (50) |
| runs: a lane that leaves its node keeps its run | test_rowpass, the sums by node in runs (41) |
| runs: the open runs left unwritten | test_rowpass, the sums by node in runs (192) |
| runs: a weighted lane keeps its run of w across nodes | test_rowpass, sum w by node in runs (41) |
| runs: a run written to the node entered, not the one left | test_rowpass, the sums by node in runs (82) |
| runs: the lanes share one run | test_rowpass, the sums by node in runs (50) |
| a pass ignores the batch a consumer fixes | does not compile: `passBatch`'s `static_assert`, through test_rowpass |
| swap the two trees `rollPass` hands it | the debug check of the forest caches, in test_sampler (assert) |
| give the sums the previous tree's map | the debug check of the map, in test_sampler (assert) |
| restore the float exclusion | `testFusedSuffstatDeclines` (15) |
| restore the shared shift's refusal | test_level_shift, the float orbit (8) |

Two mutants no test in tests/cpp kills. Forming the products of a weighted `sumRows`'s first `n % 5` rows apart from
their adds moves 13 of the 57 equivalence scenarios on the reference build; test_rowpass makes those products exact,
since whether they fuse is each copy's own choice and not the code's. Hinting at no line of row numbers changes speed
and no value.

## The timing that decides the texts

Arms: main double, branch double (the control), branch single, and branch single on two passes (the combined pass
off, for C8 and D1), in one session on each machine, their order rotated each round. A process runs one arm: 30 warm-up sweeps, then three blocks of 10 (of 20 at 100,000 rows),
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

Changed at 1089ef02b and 1f2bbef3f, once the timing was in; what follows is the plan's proposal, and
[Landing](#landing) names the calls made since. The places: the `storage` items of
[dbartsControl.Rd](../../man/dbartsControl.Rd) and [bart.Rd](../../man/bart.Rd), and the `storage = "single"` sentence
of [NEWS.Rd](../../inst/NEWS.Rd). If the Ryzen agrees with the i3, the help would say:

> "single" keeps it in single precision. With several chains on a million or more observations this can make a fit
> about 1.3 times as fast, depending on the machine. Below about 100,000 observations, or with one chain, expect
> little or no gain.

Today's claim of 10 to 30 percent at a million observations is too high for one chain (3 to 5 percent here) and
about right for several. Two more sentences are wrong now, whatever the timing shows. `"double"` does not give
"bitwise-identical draws to previous versions": the same data and seed give different fits in 0.9-34's `bart2` and
1.0-0's `bart`, the same function renamed. And the "dominant per-sweep gather" is the pass this plan removes.


## Landing

Lands on main on 2026-12-22 by pull request from branch float32-residual-fused-pass (dec-B984, dec-A629). The
branch's first 14 commits, built on 37b085667, were rebased onto main at 0a738a550, after approximate-draws' exact
part, and all of it then onto 04416febb, the tip of survival-multinomial-gaps:

- a2ac5bc6b and 6b14a8e7a: this plan, and its critique's findings.
- 92ae9407a: the refactor (commit 1). 265b5ee9f: single joins (commit 2).
- 208e10203: the two single-precision scenarios and their baseline.
- ec1917816, 9e95d5522: the slot layout (C7), and one read of the leaf map. 0f52144fa: the measurements above.
- 946aa63ee, 62ddb18dc, d45c22706: the first review's fixes, and why two passes win in cache.
- 3ffe8e7d8, fd4d26150: runs on arm64 (C9).
- 1089ef02b: the texts, from the timing.
- fe7ec305c: `$setControl` refuses a changed `storage`. 1f2bbef3f: the texts as their review left them.

The records commit follows them, with the speeds of
[reduced-precision-storage.md](../design/reduced-precision-storage.md) section 8.

**Reviews.** The plan took a blind critique (scratch/fp32-critique/). The engine took one reviewer over three rounds,
who ran 23 mutants of its own (scratch/fp32-review/): LAND after fixes (the tests did not pin the order of the leaf
sums, the pass chose weighted or unweighted in three places, the prefetch assumed a batch of four), then LAND, then
LAND on C9, with the x86 object code of gcc 13.3 unchanged by it. The texts, and the first rebase with its baseline,
took a second reviewer (scratch/fp32-texts-review/): FIX, for three findings, all taken.

- `$setControl` took a changed `storage` and ignored it, on main too: the control then named a precision the engine
  did not have, and a probit sampler so changed no longer ran after a save and a reload. It is refused now.
- The help gave a small fit's loss as 12 percent, which is against main's double; against this release's it is 15.
- The help and NEWS left out that the chains must run at the same time.

**The rebases.** In the first, two commits conflicted, in nine files, each where both sides had added to one place; no
line of src/ did, and `git range-diff` leaves the other 12 commits unchanged (scratch/fp32-land/conflicts.md). The
branch's baseline, recorded with the 55 scenarios of 5ae9275e, had to join main's two newer ones.
`equivalence-265b5ee9.rds` holds the 57 results of main's 1bef85f4 as they are and the branch's `single` and
`wtsingle` after them, 59 in all, their values untouched; it takes the hash of the commit that gives single the
combined pass, and every pin names it. In the second nothing conflicted, src/ and inst/include came out unchanged, and
the file took the commit's new hash.

**Timing.** [reduced-precision-storage.md](../design/reduced-precision-storage.md), section 8, and
scratch/fp32-timing/tables.md. At a million rows single is 1.27 to 1.37 times as fast as double with two or four
chains on both x86 machines, 1.15 and 1.04 with one, and on the M1 Max 1.09 with four and at most 1.03 with fewer. At
100,000 rows or fewer it gains nothing. So the option stays (D1), and single takes the combined pass everywhere (C8):
two passes win only at sizes where single gains nothing.

**The leaf sums of single precision are in double.** The kernel the plan found adding five values in single before
widening them is gone. [`sumRows`](../../src/bartcore/rowpass.hpp) widens each stored value before it is added to
anything, for a root as for a leaf, and the mutant "add in single in `sumRows`" fails test_rowpass.

**Gates** at 1f2bbef3f, the tip before the records, on --preclean installs; logs in scratch/fp32-land/logs-r1/, each
with the sha and the library:

- Reference build: the equivalence harness bitwise against 265b5ee9 (59 scenarios), the bcf one against b46c63c1 (19)
  and the multinomial one against 80b1c8d4 (11), none skipped; the four snapshot files.
- Shipped build: the 42 test files that name `storage` or `setControl` (11,875 results, 0 failed).
- tests/cpp, every target, uninstrumented.

Run on the first rebase and not again (scratch/fp32-land/logs/), since src/ and inst/include are the same and the pull
request's checks run the whole suite on the R code of both branches:
the full tinytest suite in one process (50,352 results, 0 failed), the 60 runs of the exact gates with `quick`, all
exit 0, and test_bartcore under ASan and UBSan (691 checks, no sanitizer report).
