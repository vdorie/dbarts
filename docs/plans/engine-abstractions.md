# engine-abstractions: each question a row loop asks, answered once

Status: PLANNED 2026-12-20 on main f8b1d46c8, for dec-B987 (with dec-B984, dec-B985 and dec-B986); not yet
critiqued. Built in the slices below, each with its own board item once the critique is taken.

agent: one opus implementer a slice; one opus reviewer a landing who runs the mutants; a sonnet reviewer for the
R-surface and gate-only slices (S1a, S1b, S11); a blind critique of this plan first.
rng: neutral for every slice but S7. S7 is shifting: every fit's draws move in their last digits, the
posterior does not. Single-precision draws move in S0, under its own plan.
window: before 1.0-0 (dec-B987). Engine landings are serial; S7's draw changes land once, with one re-record.
budget: about 76 to 105 agent hours to build and gate, about 20 more for reviews; engine and C code about 3,200
lines out and 1,000 in (lens estimates), about 2,100 of the removal C under src/misc; tests about 1,000 lines in.

## Goal

Each question the engine's loops over rows ask has one answer in one place: which way a row goes at a split, what
a row's value is and what is done with it, which rows reach which leaf of a tree, how a store is built and which
leaf type a sampler takes. Every case then runs at the speed of the tuned one, the eight gaps of dec-B985 are
closed, the variance forest uses the mean forest's leaf map and row pass, the package's own pnorm is the one pnorm
(dec-B986), and checks fail when a new case takes a slow copy.

## Context

### What the code does today

The types are sound: the leaf kind and the stored precision are template parameters, the moves are written once for
every leaf, and the family is a run-time choice (dec-B767). Below them the loops over rows are written once per case:

- **Which way a row goes.** [`Tree::partitionChildren`](../../src/bartcore/tree.hpp) picks among nine arms: two
  go to the C kernels of [partition_body.c](../../src/misc/partition_body.c) (350 lines of macros included ten
  times, its vector body written twice, compiled per instruction set), one to
  [`misc_partitionIndicesSparse`](../../src/misc/partition.c), six to
  [`partitionIndicesScalar`](../../src/bartcore/tree.hpp) over
  [`partitionByPredicate`](../../src/bartcore/tree.hpp). A column with any missing value takes the plain loop in
  both directions; so does every factor. Prediction has three more loops in
  [`partitionFlatIndicesOver`](../../src/bartcore/tree.hpp), and the test rows walk each tree one row at a time
  through [`findBottomNodeForRow`](../../src/bartcore/tree.hpp). On arm64 at 100,000 rows a factor costs 1.5 to 1.8
  times a number, a missing value 1.2 to 1.3 times, a test row 7 to 12 ns a tree against about 2 for a training row
  (scratch/abstraction-audit/design/findings.md, machine/findings.md).
- **A row's value and its sums.** S0 replaces the hand-unrolled passes
  ([`rollTreeResidual`](../../src/bartcore/chain.hpp), [`fusedRollPass`](../../src/bartcore/chain.hpp),
  [`finalizeTotalFits`](../../src/bartcore/chain.hpp)) and the eight C sum kernels with one header.
- **Kept or live trees.** Eight replay loops in chain.hpp
  ([`predictFromSavedSample`](../../src/bartcore/chain.hpp), [`predictFromCurrentTrees`](../../src/bartcore/chain.hpp),
  their `Multi` twins, the per-forest pair and [`predictVariance`](../../src/bartcore/chain.hpp)) and three Sampler
  entries ([`predictColumns`](../../src/bartcore/sampler.hpp), [`predictPerForestColumns`](../../src/bartcore/sampler.hpp),
  [`predictVarianceColumns`](../../src/bartcore/sampler.hpp)); the variance entry has no live-tree branch, which
  is gap 4.
- **The variance forest.** [`VarianceForest`](../../src/bartcore/chain.hpp) keeps a factor a row a tree
  ([`factorByTree`](../../src/bartcore/chain.hpp), 8 bytes), forms each tree's residual with two divisions and a
  square root a row ([`formTreeResidual`](../../src/bartcore/chain.hpp)), and its leaf
  ([`ConstantVarianceLeaf`](../../src/bartcore/model.hpp), concept [`ScaleLeafModel`](../../src/bartcore/model.hpp))
  walks its rows again each time it is scored. A variance tree costs 2.6 to 3.4 times a mean tree.
- **Linear leaves.** [`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp) reads the
  covariate count from the object at every row.
- **Stores and leaf types.** Four Sampler constructors build the store; the two for several forests and multinomial
  go through [`denseCreationPredictorSource`](../../src/bartcore/data.hpp), which drops sparse columns (gap 5).
  [`createSamplerOverStore`](../../src/bartcore/facade.hpp) repeats [`createSampler`](../../src/bartcore/facade.hpp)'s
  choice of leaf type without the single and monotone arms (gap 6).
- **pnorm.** Under R, [`ext_pnorm`](../../src/include/external/nmath.h) is R's `Rf_pnorm5`, which scales through
  `ldexp` several times an evaluation; the non-R build compiles a renamed copy in standalone/nmath. The latent draws
  of the logistic, ordinal, negative binomial and multinomial families evaluate it 6 to 30 times a row.

The evidence: scratch/abstraction-audit/ (the two lenses with their prototypes, and the synthesis),
scratch/hot-loop-audit/ (suspects.md, tables/, patches/) and scratch/path-consistency/ (written-twice.md,
inventory.md).

### What each slice needs from S0

S0 (float32-residual-fused-pass, on its branch at c5ba3683f) adds `src/bartcore/rowpass.hpp`. This plan builds on
that header as the branch has it:

| S0 piece | what it is | used by |
|---|---|---|
| `BARTCORE_ALWAYS_INLINE` | forced inlining, behind the gcc/clang guard | S2, S3, S4, S7 |
| `forEachBatch<Width>` | the one unrolled loop | S7a (scoring sums), S4 (gathering a leaf's rows) |
| `forEachRow<Stored>(n, value, consume...)` | forms a batch of values, rounds to the stored type, hands each to every consumer | S7b, S7c |
| `GatheredFit`, `ResidualRolled`, `ResponseLess` | a row's value | S7b adds a multiplicative sibling |
| `StoreRow`, `WarmRows`, `AddToLeaf<LeafSum>` | what is done with a value | S7b; S7c adds a third `LeafSum`; S9 retimes `WarmRows` |
| `LeafBanks` (`count = 4`) | the one owner of the bank count | S7a (I1); S7's eight-bank trial changes only `count` |
| `RowSums`, `sumRows` | a leaf's sum w and sum w z, in fives | S7b's leaf scoring; S8 deletes what they replaced |

S3 adds a forced-unroll macro, `BARTCORE_UNROLL`, beside `BARTCORE_ALWAYS_INLINE`. C3's 5,000- and 20,000-row
cells join S0's timing session; if that session has run without them when S7 starts, S7 runs them.

### Branches in flight

`git diff --stat main...<branch>`, read 2026-12-20:

- **host-neutral-engine** (df6933131): no file under src/bartcore, none under standalone/. It rewrites the bridge
  and adds src/sampler_build.cpp, where the refusals of sparse predictors and per-column n.cuts with several forests
  and multinomial now live, and where the bridge calls [`createSampler`](../../src/bartcore/facade.hpp) and
  [`createSamplerOverStore`](../../src/bartcore/facade.hpp). It touches tests/cpp/Makefile beside the
  `r-math-symbols` target. S1b and S6 edit its files, so they follow it. S4 changes one condition in the bridge's
  predict entry, which host-neutral-engine also rewrites: whichever lands second rebases that hunk.
- **approximate-draws-s3** (edf49ee26): chain.hpp, model.hpp, sampler.hpp, facade.hpp and combiner.hpp (setters
  that mark rows, the latent step, the sampler's constructors' option plumbing) and new pg*.hpp files. No change to
  tree.hpp, scan.hpp, src/misc or src/external. Its draw changes are opt-in ("shifting where it is selected"), so
  it need not join S7. It conflicts textually with S6 (Sampler's constructors) and S7 (chain.hpp, model.hpp);
  whichever lands second rebases.
- **float32-residual-fused-pass** (S0): chain.hpp, tree.hpp, combiner.hpp, facade.hpp, moments.c, rowpass.hpp.
  Every slice here but S1a, S10 and S12 waits for it.

## Decision

For the maintainer (each changes what a user sees):

- **D1. Test rows with several forests (S5).** dec-B985 closes the gap; the shape is open. Recommended: `test =` on a
  fit with `forest()` terms fills `yhat.test` with the combined fit on the scale of `yhat.train`, equal to
  `predict(fit, newdata, type = "bart")` for the same draws, and each forest's test fits stay with
  `predict(..., type = "forest")`; the sampler's own `$predict` returns the combined fits where it now refuses and
  points to `$predictForests`, which keeps giving the per-forest fits. Alternative: `yhat.test` also carries each
  forest's test fits. What would change it: a consumer that
  reads per-forest test fits during the run.

Settled here, each with its alternative. C1 to C14 are the synthesis's implementation calls
(scratch/abstraction-audit/synthesis/decisions.md, I1 to I14); three are changed (C5, C11, C13), with the
evidence. C15 and C16 move two items of the synthesis's slice outline; C17 and C18 are S12's.

- **C1 (I1). Values stay pure; every write is a consumer's; `LeafBanks` owns the bank count, and scoring in place
  uses it.** Alternative: a value that writes a second array as it is formed (the design lens's `ProductRolled`).
  The machine lens's first eight-bank trial silently dropped four banks because scoring named its banks by hand.
- **C2 (I2). The variance roll stores r = w e^2 / s^2 of the other trees and multiplies it in place,** one array
  restarted each sweep. Alternative: a precision array plus the squared-residual array, one stream more.
- **C3 (I3). Two passes against one below 20,000 rows is timed (5,000 and 20,000 rows, double and single), and a
  row cutoff is adopted only if both machines gain;** it then joins S7, since it moves small default fits.
  Alternative: the combined pass everywhere.
- **C4 (I4). One portable block-mask partition loop; the NEON and AVX2 partition kernels go, with no per-ISA mask
  function.** Block width 32 or 64 is chosen by S2's sweep timing on both machines. Alternative: a dense-numeric mask
  chosen by instruction set. Loop alone on x86, AVX2 wins only near 200 rows (1.27 against 1.33 ns, 1.44 against
  1.72).
- **C5 (I5), changed. Sparse columns take the plain two-pointer loop, chosen by the row test's type, written in
  C++ over the row test; [`misc_partitionIndicesSparse`](../../src/misc/partition.c) goes with the rest of the C
  partition files.** The synthesis kept "today's loop", which is that C function. It is the same pairing as
  [`partitionByPredicate`](../../src/bartcore/tree.hpp) (each swaps the k-th misplaced row from the left with the
  k-th from the right), so keeping it in C keeps a copy for no reason. A portable bit count for
  [`SparseColumnData`](../../src/bartcore/data.hpp) is timed in S9, not after 1.0-0: it moves no draw, at R's x86
  baseline `std::popcount` is a library call in every sparse read (machine lens), and nothing about it needs the
  release. Alternative: keep the C function until after 1.0-0.
- **C6 (I6). Test rows are routed by blocks through the row test, with no stored test-row leaf map.** Alternative: a
  map of 4 bytes a test row a tree (13.9 against 25.8 ms on x86 at 100,000 and 100,000 rows), with state to keep
  current through setters and restore.
- **C7 (I7). The AVX add file stays;** a portable batch is 20 percent slower at 1,000 elements and gcc does not
  vectorize the plain loop at -O2. Alternative: drop all dispatch.
- **C8 (I8). The covariate count is a template parameter for 1 to 4 with one general body, under a forced-unroll
  macro;** without it gcc is 10 percent slower at 3 covariates. Alternative: locals under a run-time count, which gain
  nothing.
- **C9 (I9). The store build lands in S6, after host-neutral-engine.** If host-neutral-engine is not ready when S5
  lands, the one-call fix (the two constructors read
  [`creationPredictorSource`](../../src/bartcore/data.hpp)) lands alone with gap 5's tests, edited where the bridge
  then has its refusals. Alternative: the one-call fix first in every case.
- **C10 (I10). Several forests' test rows are built on S4's routing,** not as the board item's standalone 150 lines.
- **C11 (I11), changed. The loop audit's arms:** arm 1 is in S0; arm 2 is rebuilt on the row test as S7a; arms 4
  and 6 and the prefetch hint are S9; arm 7 is S10 under Order 45; arm 5's pnorm half is S12. **Arm 3 (the weight
  total read from the node when the weights are the data's own) and arm 5's `pow(x, 1.5)` half go to S7, not to S0
  or S9:** both move draws. The loop audit's report says of arm 3 "same here (these weights add exactly); in
  general, last digits" (the node's sum is taken in another order than the pass's banks), and suspects.md lists A9
  among the changes that move the last digits; in the Polya-Gamma series a moved bound can flip an acceptance.
  Alternative: as the synthesis had it, arm 3 in S0 or S9, which would move weighted fits outside the one landing.
- **C12 (I12). S2 is neutral.** The block loop keeps today's pairing, and the root's rewrite to the identity order
  applies exactly where it does today (a dense numeric column with no missing value). Fits with missing values do not
  move: equal hashes in both lenses, both machines. Board item missing-fast-partition's rng note is corrected.
  Alternative: treat S2 as shifting, as dec-B985's record expected.
- **C13 (I13), changed. The checks are S11 as written below, with two changes.** The source check that every
  refusal string names a ruling or board item is dropped: it would put process history into code comments, which
  the code-comment rule forbids; the reasons live instead in the cell test's exception list, as plain constraints.
  The check against `std::is_same_v<ResidT` outside the two static assertions lands with S2, not after S7: on S0's
  branch only the two assertions remain. Alternative: the synthesis's four greps, landing after S7.
- **C14 (I14). No intrinsics and no template on the family anywhere in src/bartcore;** the one hand unroll is
  `forEachBatch`. S11 checks it.
- **C15. Eight sum banks are decided in S7 and not deferred past 1.0-0.** `LeafBanks::count = 8` is timed in S7 at
  four chains on x86 and adopted only if both machines gain at least 2 percent; otherwise it is dropped. Adopting it
  later would move released draws. Alternative: the synthesis's "after 1.0-0, only if a four-chain x86 cell gains".
- **C16. linear-leaf-sums-accumulator (Order 58) is re-measured at S7's start, after S3,** and joins S7 as S7d if
  it still pays on both machines; otherwise its item closes. It moves linear-leaf draws, never released, so its
  cheap time is S7's one re-record. Alternative: the synthesis's "after 1.0-0".
- **C17. The pnorm file moves into src/external and both builds compile it** (S12). standalone/ is excluded from
  the package tarball (.Rbuildignore), so the non-R copy there cannot be the R build's file. Alternative: compile
  standalone/nmath/pnorm.c from the R build's Makevars, which reaches outside src/ into a directory the package
  tarball does not carry.
- **C18. S12's grid gates in tests/cpp as test_nmath.cpp gates today (bitwise on the reference host, a relative 1e-13
  elsewhere), and a tinytest compares the package's pnorm with R's on a smaller grid through an internal entry,**
  so every `R CMD check`, CRAN's platforms included, runs it ("a test against R's pnorm on a grid at every build",
  dec-B986). Alternative: tests/cpp alone, which CRAN never runs.

## Constraints

- Default draws stay bitwise in every slice but S7; S7 moves them once. The bitwise gates are the reference build's
  (arm64); x86 hashes are read beside the timings, not as a landing gate (dec-B769).
- Engine code stays R-agnostic, Doxygen in the LLVM house style; no intrinsics in src/bartcore; no development-build
  state objects are owed (compatibility is owed to 0.9-34 only).
- Out of scope, after 1.0-0: forest set-up shared across forest kinds and one forest type for both kinds (dec-B764,
  dec-B987); dec-B763 and dec-B767; a stored test-row leaf map; the refusals R7, R8 and the others of inventory.md that
  are not among the eight.
- Every user-visible message follows dec-B920 (plain words, base R's messages as the model).

## Order

| landing | slices | tier | draws | waits for |
|---|---|---|---|---|
| A | S0, its own plan | engine | single precision only | in flight |
| B | S12 pnorm | engine | none | nothing (any slot; recommended right after A) |
| C | S2 row test; S8 src/misc; S11a bench cells and source check; S11b cell test | engine (S11 slices gate-only) | none | A |
| D | S3 covariate count; S9 small loop fixes | engine | none | A; C for S9's sparse timing |
| E | S4 replay and routing; S5 several forests' test rows | engine | none | C |
| F | host-neutral-engine, its own plan | engine | none | when ready |
| G | S1b per-column n.cuts; S6 store build and leaf chooser | engine (S1b R surface) | none | F; S0's D1 for single |
| H | S7 the draw-moving landing; S11c cost table | engine, shifting | every fit, once | C, D, E |
| - | S1a survival sparse, multinomial subset | R surface | none | nothing; outside the engine queue |
| - | S10 R per-call costs | R surface | none | with Order 45 |

- Landings are serial in the order shown, except that F, G and H go in whichever order is ready first (S7 does not
  depend on host-neutral-engine), and approximate-draws-s3 lands between any two when ready.
- Within a landing the slices are built on one branch in slice order and merged once. S11a and S11b are written
  against S2's types and reviewed at the gate-only tier.
- S12 is independent of every row slice; it rebases one hunk of tests/cpp/Makefile against host-neutral-engine's.

## Slices

Batteries, used below by name (exact commands under [Verification](#verification)):

- **Neutral battery**: tests/cpp plain and under ASan+UBSan; the full tinytest suite in one process; the equivalence
  trio `--bitwise`; the four arm64 snapshot files unchanged; the cheap chain (lintr::lint_package, air, rc-codoc,
  win-drift, check-lint-rule, doc-freshness, verify-anchors).
- **Shifting battery**: the neutral battery's tests, then the snapshot files regenerated by replaying whole files,
  the three equivalence baselines re-recorded with their MANIFEST rows naming the oracle (rule P17), the new
  baselines compared in statistical mode against the previous ones, and the exact gates named in the slice.
- **Bench rule**: bench-cells.R (S11a) on both machines, main against the branch, arms alternated by process; x86 the
  minimum over 5 rounds, arm64 the median over 9 (its minima move with the clock). A slice passes when no named cell
  is slower than main by more than 2 percent on either machine and every target cell is below 0.98 on both. The lens
  figures are expectations, not bars; a target cell that gives less than half its expected gain goes to the reviewer
  with a profile. For neutral slices the fitted-value hashes the script prints equal main's on
  both machines. bench-sampler.R compare against the current baseline (bench-sampler-127f04ee.csv) on a quiet laptop,
  maintainer-run, for every slice that touches a sweep.

### S12. pnorm: the package's own, the one pnorm

- **States once:** the normal distribution function. One file, src/external/pnorm.c, holds R 4.6.2's `pnorm5` and
  `pnorm_both` with their power-of-two scalings written as products (`ldexp(x, -1)` as `0.5 * x`;
  `ldexp(trunc(ldexp(X, 4)), -4)` as `trunc(X * 16.0) * 0.0625`), defining `dbarts_pnorm5` and `dbarts_pnorm_both`.
  A product by a power of two is the exact `ldexp` under round-to-nearest, subnormal results included, so the
  values are R's; the loop audit found 0 of 20,000,000 differing on arm64 and x86.
- **Removes:** standalone/nmath/pnorm.c (286 lines); the `Rf_pnorm5` declaration and both `ext_pnorm` branches of
  [nmath.h](../../src/include/external/nmath.h), which become one.

```c
/* today, nmath.h: two pnorms, chosen by build */          /* after: one, every build */
#ifdef DBARTS_HOST_STANDALONE                              extern double dbarts_pnorm5(double, double, double,
#  define ext_pnorm(...) dbarts_nmath_pnorm5(...)                                      int, int);
#else                                                      #define ext_pnorm(_X_, _MU_, _SD_, _LT_, _LG_) \
#  define ext_pnorm(...) Rf_pnorm5(...)                      dbarts_pnorm5((_X_), (_MU_), (_SD_), (_LT_), (_LG_))
#endif
```

- **Steps.** (1) Add src/external/pnorm.c from scratch/hot-loop-audit/patches/arm5.patch's normalCdf.c, renamed, with
  R's license header; add it to src/external/Makefile, which the Windows build shares. (2) nmath.h: one `ext_pnorm`. (3)
  standalone: prefix.h maps `pnorm5` and `pnorm_both` to the package's names so the copies of pt.c and pgamma.c call
  the one pnorm; the standalone build compiles src/external/pnorm.c; standalone/nmath/README says pnorm lives in
  src/external. (4) tests/cpp/Makefile: `R_MATH_NAMES` drops `Rf_pnorm5`; `r-math-symbols` fails if dbarts.so
  imports `Rf_pnorm5` or defines any `pnorm5` but `dbarts_pnorm5`; `standalone-math` fails if the standalone library
  defines `dbarts_nmath_pnorm5`. (5) test_nmath.cpp's pnorm rows compare `dbarts_pnorm5` with libR's, adding
  points a few ulps either side of 0.67448975, sqrt(32), 8.2924 and 38.4674 and of each `trunc(16 x)` step in
  [-8, 8], both tails, log and not. (6) An internal entry (a test hook, as the callback test hooks are) and a tinytest
  comparing it with `stats::pnorm` on about 2,000 points, relative 1e-13.
- **Tier:** engine (it changes the routine every latent draw calls). **Draws:** none on the reference build (proof
  above; the grid pins it bitwise). Elsewhere a compiler that fuses a product and an add where R's own build did not
  could differ from R's pnorm in a last bit; the 1e-13 gate allows that, and the package's pnorm is then the one every
  caller gets. **RNG class:** neutral.
- **Gates:** the neutral battery; `make r-math-symbols standalone-math` in tests/cpp; the grid bitwise on the
  reference build.
- **Bench:** logistic, ordinal, nbinom and multinomial at 5,000 rows, 75 trees; target 0.91 to 0.96 (the audit's 4 to 9
  percent).
- **Mutants:** a scaling product changed (`0.0625` to `0.125` with `* 8.0`); `swap_tail` dropped; `ext_pnorm` under R
  routed back to `Rf_pnorm5` (the symbol check must fail); prefix.h's `pnorm5` mapping removed with the old copy
  restored (the standalone one-pnorm check must fail).
- **Board:** closes engine-own-pnorm (31.5) and arm 5's pnorm half of 31. **Hours:** 3 to 5.

### S2. One row test, one partition loop

- **States once:** which rows a rule sends right, for any storage and kind of rule; and the loop that moves them.
  `withRowTest(data, rule, use)` is the one place a column's storage and a rule's kind are looked up, built on
  [`withColumnCodes`](../../src/bartcore/scan.hpp), which moves into a new header, src/bartcore/rowtest.hpp, beside
  the test objects (`AboveCut`, `AboveCutMissingLeft`, `InCategories`, `InPooledCategories`, each over `DenseCodes`
  or `RankedCodes`). The objects are listed in one `std::tuple` type that `withRowTest` dispatches over and the
  permutation test iterates, so a new one cannot escape the test. `partitionRows(rows, n, goesRight)` is the one loop:
  blocks of 32 or 64 rows whose misplaced rows are noted without a branch, then the two-pointer tail; a test type over
  `RankedCodes` takes the tail alone (C5).
- **Removes:** [`partitionByPredicate`](../../src/bartcore/tree.hpp), [`partitionIndicesScalar`](../../src/bartcore/tree.hpp)
  with its `CodeStorage`, `PartitionRule` and `MissingAwareSplit`, and the nine-arm body of
  [`Tree::partitionChildren`](../../src/bartcore/tree.hpp) (tree.hpp about -143 +28); partition.c,
  partition_body.c, partition_sse2.c, partition_sse4_1.c, partition_avx2.c, partition_neon.c and partition.h
  (599 lines of C); the partition half of simd.c's table and its five build rules. The prediction loops of
  [`partitionFlatIndicesOver`](../../src/bartcore/tree.hpp) go in S4.

```cpp
// today: nine arms, two of them fast           // after
if (data.splitsBySubset(variable)) { ...4 arms }  if (isRoot && !inPlaceRoot && takesIdentityRoot(data, variable))
else if (data.columnIsSparse(variable))            std::iota(rows, rows + numRows, index_t{0});
  hasMissing ? scalar<sparse, missingAware>      const size_t numOnLeft = withRowTest(data, node.rule,
             : misc_partitionIndicesSparse(...);   [&](auto goesRight) { return partitionRows(rows, numRows,
else if (data.hasMissing[variable])                                                       goesRight); });
  scalar<dense, missingAware>(...);  // 4 ns/row
else isRoot ? misc_partitionRange(...)           // missing sent left: one added to both sides takes naCode to 0
            : misc_partitionIndices(...);         bool operator()(size_t i) const
                                                    { return xint_t(codes.at(i) + 1) > xint_t(cut + 1); }
```

- **Tier:** engine. **Draws:** none (C12). **RNG class:** neutral.
- **Gates:** the neutral battery; a tests/cpp permutation test (after machine/micro/ptest.cpp) of every object in
  the tuple against the naive two-pointer loop, n from 0 to 400, every split share, under ASan+UBSan; the
  `test-engine-constants.R` pin on the root's two orders still holding; test-simd.R narrowed to the vector adds.
- **Bench:** numeric, 5% missing (each direction), factors of 10 and 80 levels, sparse at 5% filled; 200, 5,000 and
  100,000 rows; 75 trees. Targets: missing and factors (x86 / arm64 lens figures 0.57-0.69 / 0.61-0.76 and
  0.49-0.54 / 0.49-0.59). Numeric must not lose at 200 rows by more than 2 percent; block width is the one of 32 and
  64 that passes on both machines, 64 where both do.
- **Mutants:** the pairing changed (the k-th left miss swapped with the (k+1)-th right); the missing-left offset
  dropped; a mask bit shifted (`code + 1`); the tail loop skipped; the identity rewrite extended to columns with
  missing values (the trio's `missing` scenario must fail).
- **Stacks on:** S0 (tree.hpp's leaf sums). **Board:** closes missing-fast-partition (43.4), its rng note changed
  to neutral. **Hours:** 6 to 8.

### S8. src/misc without per-instruction-set kernels

- **Removes:** the moments code with no caller in the package and moments_sse2.c (W13; about 1,500 lines with what
  S0 left of moments.c, keeping the two sums of squares the engine calls; their only other caller is
  benchmarks/kernels/bench.c); the partition files' build rules S2 freed;
  the per-ISA flags only those files needed (SSE4.1, AVX2) from configure.ac's checks, src/misc/Makefile and the
  Windows files. simd.c keeps the add table (C7). benchmarks/kernels drops its partition and moments cells, and
  docs/design/kernel-vocabulary.md is rewritten to what is left.
- **Tier:** engine (build flags). **Draws:** none. **RNG class:** neutral.
- **Gates:** the neutral battery; `autoreconf -i` if configure.ac changes, then a `--preclean` install; win-drift;
  CI check-standard on its six configurations, since the build flags change.
- **Mutants:** none beyond the battery; the review reads the build files on both platforms.
- **Stacks on:** S0, S2. **Hours:** 3 to 7.

### S3. The leaf-covariate count fixed at compile time

- **States once:** the number of covariates, as a template parameter `q` of one body for q from 1 to 4, a general
  body above; the cached and uncached forms become one body with a `bool` parameter. `BARTCORE_UNROLL` (gcc
  `#pragma GCC unroll`, clang `loop unroll(full)`, nothing elsewhere) sits beside `BARTCORE_ALWAYS_INLINE`.
- **Removes:** the two hand loops of [`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp)
  (about +45 -40).

```cpp
// today: q read at every row                    // after
for (j = 0; j < numCovariates_; ++j) ...           withCount(numCovariates_, [&]<std::size_t q> {
                                                     cached ? sumRowsOf<q, false>(...) : sumRowsOf<q, true>(...); });
```

- **Tier:** engine. **Draws:** none (the statements and their order are today's). **RNG class:** neutral.
- **Gates:** the neutral battery; hashes equal main for 1 to 4 covariates and for 6 (the general body), on both
  machines; a tests/cpp test of the general body against the fixed ones on the same rows.
- **Bench:** linear leaves, 1 and 3 covariates, 200, 5,000 and 100,000 rows; gcc x86 with and without the unroll.
  Targets: x86 0.40-0.70, arm64 0.24-0.47.
- **Mutants:** the dispatch off by one (q + 1 sent to the body for q); the symmetric fill of the crossproduct dropped;
  the projection not zeroed on the cached path.
- **Stacks on:** S0 (the macro's home). **Board:** reshapes linear-leaf-sums-accumulator (58): C16.
  **Hours:** 3.

### S9. The loop audit's small neutral fixes

- **The change.** Arm 4: whether any column can run out of cuts is decided once a sweep and at data setters, and
  when none can, [`hasAnyAvailableVariable`](../../src/bartcore/tree.hpp) answers at once; the tree prior's
  growth probability and its logs come from a table by depth, rebuilt when base or power is set
  ([`CGMTreePrior`](../../src/bartcore/model.hpp)); small fills are plain loops. The node-list step is left out
  (measured -1 to 0). Arm 6: multinomial probabilities are formed only on sweeps that keep a draw
  ([`MultinomialForestCombiner`](../../src/bartcore/combiner.hpp)), the non-finite stop kept. The prefetch hint in
  `WarmRows` is timed again on x86 at 75 and 200 trees; it becomes an architecture switch only if x86 still loses
  with it. A portable bit count in [`SparseColumnData`](../../src/bartcore/data.hpp) (C5) is timed on sparse cells
  and kept if x86 gains and arm64 does not lose.
- **Tier:** engine. **Draws:** none (the table holds the same values the calls return). **RNG class:** neutral.
- **Gates:** the neutral battery; multinomial-equivalence `--bitwise` covers arm 6.
- **Bench:** 200 rows with 10 and 100 predictors (target: x86 0.81-0.84, arm64 0.85-0.90); multinomial at 200 and
  5,000 rows; 100,000 rows at 75 and 200 trees for the hint; sparse at 5% filled, 5,000 and 100,000 rows.
- **Mutants:** the availability flag not reset by `setPredictor` with a factor; the prior table not rebuilt on
  `setModel` with a new power; probabilities skipped on a kept sweep.
- **Stacks on:** S0, S2 (sparse reads). **Board:** with S7, S10 and S12, closes hot-loop-cost-audit (31).
  **Hours:** 4 to 6.

### S4. One replay: for each leaf, these rows

- **States once:** "for each leaf of each tree of a forest, the rows that reach it", over kept or live trees, with
  the leaf values added or multiplied in. `forEachTree(source, forest, ...)` with `KeptTrees{slot}` or `LiveTrees{}`;
  a tree takes a block of rows to its leaves through S2's row tests (`routeRows`), 4-byte row numbers; the combiner is
  `Add{out}` or `Multiply{out}`.
- **Removes:** chain.hpp's eight replay loops, the row-at-a-time walk of test rows in
  [`routeTestRows`](../../src/bartcore/chain.hpp)'s per-tree step, the three loops of
  [`partitionFlatIndicesOver`](../../src/bartcore/tree.hpp), and the variance loops' zero-fill, add, multiply;
  Sampler's six predict entries become two (about 330 lines out, 130 in, design lens). The bridge's
  `hasVarianceForest && capacity > 0` becomes `hasVarianceForest`, which closes gap 4.

```cpp
// today: one loop per source and combination     // after
predictFromSavedSample(slot, ...); predictFromCurrentTrees(...);    forEachTree(KeptTrees{slot} | LiveTrees{}, forest,
predictFromSavedSampleMulti(...); predictVariance(...); ...           [&](const auto& tree) {
for (i : testRows) leaf = tree.findBottomNodeForRow(data_, i);          replay(tree, columns, rows, Add{out});  // or Multiply
                                                                    });
```

- **Tier:** engine. **Draws:** none; predictions bitwise (each row takes one addition or product a tree, in tree
  order). **RNG class:** neutral.
- **Gates:** the neutral battery; predictions bitwise equal to main for every predict entry, kept and live, one and
  several forests, multinomial, variance; test fits bitwise for `test =`. A new tinytest: a sampler with a variance
  forest and no kept trees returns means and variances in the shape a sampler with kept trees returns (dec-B985).
  Test-row counts not a multiple of the block (1,001).
- **Bench:** `test =` at 1,000 and 100,000 training and test rows, numeric and factor (target x86 0.31-0.37, arm64
  0.26-0.33); `predict` at 100,000 rows, numeric and factor (target 0.34-0.54 / 0.28-0.45).
- **Mutants:** the variance combiner adding instead of multiplying; the live source reading saved slot 0; the last
  partial block skipped; the mean forest's scale and shift applied twice.
- **Stacks on:** S2. **Board:** closes variance-predict-live-trees (43.5); clears dec-B763's way (two predict entries).
  **Hours:** 8 to 10.

### S5. Several forests' test rows

- **The change:** the multipliers' basis is carried at the test rows (set with the test predictors, read from the
  test data as `predict(fit, newdata)` reads it); the combiner blends each forest's raw test fits, which S4's replay
  gives, as it blends the training fits. [`testFitsAreDefined`](../../src/bartcore/chain.hpp) and the R refusal go;
  the sampler's `$predict` refusal is resolved per D1.
- **Tier:** engine, with an R-surface part (D1). **Draws:** none; training draws bitwise. **RNG class:** neutral.
- **Gates:** the neutral battery; test fits equal `predict(fit, newdata)` on the same draws, with and without a basis,
  several forests and a shared-sd group; training draws bitwise against main.
- **Mutants:** the training basis used at the test rows; every forest blended with forest 0's fits.
- **Stacks on:** S4. **Board:** closes several-forests-test-rows (43.8), reshaped onto S4 (C10). **Hours:** 6 to 8.

### S1b. Per-column n.cuts with several forests

- **The change:** the refusal in host-neutral-engine's sampler_build.cpp (today
  [`refuseUnsupportedAmplitudeComposition`](../../src/R_interface_bartcore.cpp)) and its R twin go; the store already
  takes per-column caps for every model. Tests: `setCutPoints` and the state round trip under uneven caps; the
  refusal pin in test-bcf-creation.R is turned around; the Rd text.
- **Tier:** R surface. **Draws:** none. **Gates:** the touched test files, lint, air, doc-freshness, codoc.
- **Stacks on:** host-neutral-engine. **Board:** closes multiforest-per-column-ncuts (43.7). **Hours:** 2 to 3.

### S6. One store build, one leaf chooser

- **States once:** building the store, in one private Sampler function the four constructors call, each reading
  [`creationPredictorSource`](../../src/bartcore/data.hpp); and the choice of leaf and stored type, in one
  function taking a generic lambda that makes the sampler, used by [`createSampler`](../../src/bartcore/facade.hpp)
  and [`createSamplerOverStore`](../../src/bartcore/facade.hpp).
- **Removes:** [`denseCreationPredictorSource`](../../src/bartcore/data.hpp), the store build in three of the four
  constructors and their copied chain set-up, the second leaf choice (about 250 lines, machine lens); the refusals of
  sparse predictors with several forests and multinomial in sampler_build.cpp and R, each lifted with a test.

```cpp
// today                                                   // after
Sampler(...several forests...) : data_(build(denseCreation-   std::unique_ptr<SamplerBase> createSampler(store, model, options,
  PredictorSource(x)...)) { ...chains, kept trees again... }    rngs) { return withLeaf(model, options,
createSamplerOverStore: if (monotone) ... else double only      [&]<class L, class Held>() { return make<L, Held>(...); }); }
```

- **Tier:** engine. **Draws:** none. **RNG class:** neutral.
- **Gates:** the neutral battery; tests/cpp's factory call sites (about 60, in test_model, test_state,
  test_monotone, test_moves, test_capi); sparse predictors with several forests and with multinomial through state,
  setters and predict; `xbart(storage = "single")` honored if S0's D1 keeps single, with its tests.
- **Mutants:** the multinomial constructor reverting to the dense view; the chooser losing the monotone arm for the
  store path; the single arm dropped.
- **Stacks on:** host-neutral-engine; S0's D1. **Board:** closes sparse-every-forest-model (43.6), and
  xbart-storage-single (43.9) if D1 keeps single (if not, 43.9 is an R-surface removal of the argument in this
  landing). It takes the constructors out of dec-B763's and dec-B767's way. **Hours:** 10 to 14.

### S7. The draw-moving landing

One feature, merged once; the shifting battery runs once, at its end. Slice order: S7c's timing first (it decides
what joins), then S7a, S7b, S7c, S7d.

**S7a, scoring a proposal in place.**

- **States once:** a proposed split's two children's sums, from the row test, without moving a row; rows move only
  when the move is kept (6 to 21 percent of births and changes). Births and changes whose children are leaves, for
  every rule and storage S2 covers; the bank count is `LeafBanks::count` (C1). `SumScoringLeafModel` (arm 2's
  concept) admits the variance leaf once S7b lands.
- **Removes:** the reorder-and-restore around scoring in [`birthOrDeathMove`](../../src/bartcore/moves.hpp) and
  [`changeMove`](../../src/bartcore/moves.hpp) for covered proposals, with their
  [`snapshotSubtree`](../../src/bartcore/tree.hpp) copies.

```cpp
withRowTest(data, rule, [&](auto goesRight) {
  forEachBatch<LeafBanks::count>(n, [&]<size_t... k>(size_t m, std::index_sequence<k...>) {
    ((sums[k][goesRight(rows[m + k])] += y[rows[m + k]]), ...); }); });
```

**S7b, the variance forest on the leaf map and the row pass (inside its own forest type, dec-B987).**

- **States once:** where a row is in a variance tree (the mean forest's leaf map, 4 bytes) and how its value rolls:
  `r[i] * (h_j(i) * inverseNewH_{j-1}(i))`, a multiplicative sibling of `ResidualRolled` over two `GatheredFit`s
  (the second over a table of inverted leaf values, so no division a row), restarted from a fresh product at each
  sweep's first tree (C2). [`ConstantVarianceLeaf`](../../src/bartcore/model.hpp) scores from the node's (sum w,
  sum w z) as the constant leaf does; a zero-weight row adds nothing to either, a frequency weight counts w times.
- **Removes:** [`formTreeResidual`](../../src/bartcore/chain.hpp), [`applyLeafFactor`](../../src/bartcore/chain.hpp),
  [`recoverVarianceLeafValues`](../../src/bartcore/chain.hpp) and its walk, the leaf's own row walk,
  [`ScaleLeafModel`](../../src/bartcore/model.hpp), and [`factorByTree`](../../src/bartcore/chain.hpp) with its 25
  uses (state install, mutation, re-anchoring, saved trees). factorByTree is derived scratch, rebuilt from the trees at
  install, so the saved state's format is expected not to change; the builder confirms it against the
  [`stateFormatVersion`](../../src/R_interface_bartcore.cpp) registry, and if a block changes the floor moves.

```cpp
// today, per row, per variance tree              // after: the mean forest's roll, multiplying
divisor[i] = combined[i] / factor[i];              forEachRow<double>(n, ScaleRolled{r, GatheredFit{h, leafOf, m},
treeResidual[i] = meanResid[i] / sqrt(divisor[i]);     GatheredFit{inverseNewH, previousLeafOf, mPrev}},
... accumulate walks the rows again ...              StoreRow{r}, AddToLeaf<LeafSum::weightAndResponse>{...});
```

**S7c, the small draw-moving fixes, and what the timing admits.**

- Arm 3: a third `LeafSum` kind adds the response alone and reads each leaf's weight total from the node, chosen once
  a sweep when the working weights are the data's own (not logistic, nbinom or multinomial, whose weights change each
  sweep).
- A9: [`pgSeriesCoefficient`](../../src/external/random.c)'s `pow(2 / (pi x), 1.5)` becomes `t * sqrt(t)`.
- The row cutoff of C3, if its timing admits it; eight banks (C15), if theirs does.

**S7d, linear-leaf sums (C16)**, only if its re-measure after S3 pays on both machines; its own plan
(linear-leaf-sums-accumulator) is followed for the body.

- **Tier:** engine, shifting. **Draws:** S7a every fit, in its last digits; S7b variance-forest fits; S7c weighted
  fits with fixed weights (arm 3), the Polya-Gamma families (A9), and fits below the cutoff (C3) or every fit (C15) if
  adopted; S7d linear-leaf fits. Of these only gaussian and probit
  fits, weighted or not, were ever released: run on the 0.9-34 release, `bart()` and `dbartsControl()` take no
  variance forest, storage, family or leaf argument.
- **Gates:** the shifting battery. Exact gates (quick): bd-balance.R (plain, weighted, constmissing, zeroweight),
  change-balance.R, swap-balance.R, categorical-exact.R, mask-redraw-exact.R for S7a; heteroscedastic-exact.R,
  aft-hetero-pit.R, frequency-exact.R for S7b; frequency-exact.R, negbin-exact.R, logistic-reference.R for S7c;
  linear-exact.R for S7d. Arm 2's debug comparison of the scoring pass against the reordering on every proposal,
  nine families, 200, 5,000 and 100,000 rows (zero wrong counts, sum error under 1e-13 relative). Variance-forest
  fits: means of the fit, of s^2 and of the log-s error agree with main to about 10 digits over 25 sweeps, weighted
  and not, zero and frequency weights included. A debug-build check that the rolled product matches a fresh one at the
  end of each sweep within a stated bound (beside [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp)).
- **Bench**, against the tip S7 branches from (expectations from the machine lens, divided by its row-test-alone
  figures): 75 + 40, 200 + 40 and 1 + 40 at 5,000 and 100,000 rows (200 + 40, all of S7: x86 0.49-0.60, arm64
  0.62-0.71); numeric, 5% missing and factor10 at 5,000 and 100,000 rows for S7a (x86 0.72-0.91, arm64 0.79-0.96);
  gaussian, weighted and probit at 200, 5,000 and 100,000 rows; weighted gaussian for arm 3 (about 0.93); logistic
  and nbinom for A9 (0.96-0.98). C3's cells: 5,000 and 20,000 rows, double and single,
  two passes against one. C15's cell: four chains, 100,000 rows, x86.
- **Mutants:** S7a: the right child scored with the left's sums; a bank named by hand with `count` set to 8; the rows
  left reordered after a refusal; the missing direction ignored in the scoring test. S7b: the rolled product not
  restarted at the first tree; zero-weight rows counted; the old leaf table used for the inverse; the variance leaf
  map not rebuilt at `setState`. S7c: arm 3 chosen for logistic (weights that change); `t * sqrt(t)` written as
  `sqrt(t)`.
- **Stacks on:** S2 (the row test), S4 (variance replay), S3 and S9 (moves.hpp and model.hpp hunks land first).
- **Board:** finishes 31's arm 2 and arm 3; arm 5's pow half; reshapes or closes 58. The chain split (dec-B764) then
  builds its shared forest base on the map storage. **Hours:** S7a 4 to 5, S7b 14 to 18, S7c 2 to 3, the re-record
  and exact gates 2 (S7d by its own plan, about 6 if it joins).

### S1a. Survival with a sparse matrix; multinomial with subset

- **The change:** [`directResponse`](../../R/dbarts.R) admits a dgCMatrix for aft and hazard; multinomial accepts
  `subset` (counts, factor, offset matrix, weights and test rows subset together); multinomial's refusal of
  monotone and variance says what is refused in plain words (dec-B920) instead of how the code is built.
- **Tier:** R surface. **Draws:** none. **Gates:** the touched test files, the snapshots, lint, air, doc-freshness,
  codoc. **Board:** closes survival-sparse-matrix (43.2) and multinomial-subset (43.3). **Hours:** 2 to 3.

### S10. R per-call costs

Arm 7, with outer-loop-call-overhead (Order 45): the first interrupt check of a run skipped when the last was under
50 ms ago, inside [`userInterrupted`](../../src/R_interface_bartcore.cpp) and off while a test fakes an interrupt;
the sampler's environment read directly inside its methods; [`controlMovesReadByNoForest`](../../R/forestDoor.R)'s
default control built once. Gates: test-monotone.R and test-capi.R (whose first form failed), then the R-surface
battery. `setModel`, `setTestPredictor`, one-row `predict`, `setPredictor` and `storeState` stay open on 45.

## The checks that catch the next case (S11)

Gate-only slices, reviewed at the R-surface tier.

**S11a, with landing C: bench-cells.R and the source check.**

- benchmarks/R/bench-cells.R: `Rscript bench-cells.R compare <libA> <libB> [cells=...] [rows=...] [trees=...]
  [rounds=...]`. Cells: numeric, missing5-right, missing5-left, factor10, factor80, sparse5, weighted, probit,
  logistic, ordinal, nbinom, multinomial, variance (1 + 40, 75 + 40, 200 + 40), linear1, linear3, test (n.test = n),
  predict, single. Each process runs one library and one cell (warm-up sweeps, then timed blocks, the median of the
  blocks); arms alternate by round; data seeds vary by round and match across arms. It prints ms a sweep, each
  cell's ratio to the numeric cell of the same library, the B/A ratio with its spread, and a hash of the fitted values.
  This is the harness every slice's bench rule uses.
- tools/check-engine-shapes.R, run by lint.yaml: (1) `is_same_v<ResidT` in src/bartcore only on a line holding
  `static_assert`; (2) `columnIsSparse(` and `sparseColumn(` in src/bartcore only in data.hpp and in
  `withColumnCodes`; (3) no `#include` of a `.c` file anywhere under src/; (4) no `<immintrin.h>`, `<arm_neon.h>` or
  `_mm` name in src/bartcore, and in src/misc only in linearAlgebra_avx.c. Like tools/check-lint-rule.R, it plants each
  violation in a temporary copy and fails if any planted case passes.

**S11b, with landing C: the cell test.**

- A compile flag, `BARTCORE_PATH_COUNTERS`, set only by tests/cpp's cell target, turns `BARTCORE_COUNT_PATH(p)` into
  an increment of a per-path counter; in every other build it is empty. Paths: block partition, plain partition,
  score in place, score by reordering, combined pass, two passes, block routing, row-at-a-time routing.
- tests/cpp/test_cells.cpp runs every cell of (dense, sparse) x (cut, missing left, missing right, factor of at most
  63 levels, pooled factor) x (weighted, not) x (double, single) x (mean forest, with a variance forest) x (no test
  rows, test rows) for 10 sweeps of 5 trees at 300 rows, through the factory, and asserts that no fallback path
  counted except in a listed cell, each listed with its reason as a plain constraint. Cells refused at creation are
  listed as refused, with the refusal's words. The list at landing C: sparse takes the plain partition (blocks
  measured slower on x86 while the rank read calls a library popcount); variance trees score by reordering (until
  S7); test rows route a row at a time (until S4); single precision with a variance forest is refused. S4 and S7
  each shrink it in their own landing.

**S11c, with landing H: the cost table and the review questions.**

- benchmarks/cell-costs.sh runs bench-cells.R's cells under `valgrind --tool=callgrind` (Linux) with collection on
  the sweep alone, and writes instructions a row a tree a cell; benchmarks/baselines/cell-costs-<sha>.csv holds each
  cell's ratio to numeric, an expected bound and, above 1.3, the reason. The script fails on a cell above its bound or
  above 1.3 without a reason. It runs in the weekly valgrind workflow; bench-cells.R's time ratios cover the
  memory-bound cells callgrind misjudges.
- Three questions join the Reviewer checklist of docs/plans/README.md: "Which cases does this fast path refuse, and
  what was measured for each?"; "For which other type, leaf, storage, weight or kind of tree does this loop exist?
  Name the copy and why it is one, or use it."; "Is any count, width or bank number written by hand where a constant
  exists?"

- **Mutants (all three):** each planted pattern of the source check; a fallback forced for missing-left (the cell test
  must fail); a new row-test type added to `withRowTest` (it must appear in the permutation test's count); a cell's
  bound lowered below its measured ratio (cell-costs.sh must fail).
- **Hours:** S11a 3 to 4, S11b 3 to 4, S11c 1 to 2.

## After 1.0-0

- Forest settings shared across forest kinds (W2) as the first half of dec-B764's shared base; then one forest type
  for both kinds, retiring the variance forest's twinned functions in chain.hpp.
- dec-B763, then dec-B767; S4 and S6 have cleared their way.
- A stored test-row leaf map, only if `test =` stays a hot path after S4.
- A short reading of the latent loops after approximate-draws-s3 lands, which rewrites them (synthesis Q5).

## Verification

Every R call sets `R_LIBS` to the slice's own absolute library; `dbarts:::buildInfo()$mode` is `reference` for the
bitwise gates; every engine commit installs with `--preclean`.

```sh
R CMD INSTALL --preclean -l $LIB .
(cd tests/cpp && make && ./test_bartcore)
(cd tests/cpp && make clean && make OPT="-O2 -g -fsanitize=address,undefined" && \
  ASAN_OPTIONS=detect_container_overflow=0 ./test_bartcore)
R_LIBS=$LIB Rscript -e 'tinytest::test_package("dbarts", lib.loc = Sys.getenv("R_LIBS"))'
R_LIBS=$LIB Rscript benchmarks/R/equivalence.R compare benchmarks/baselines/<current in MANIFEST> --bitwise --strict-coverage
R_LIBS=$LIB Rscript benchmarks/R/bcf-equivalence.R compare benchmarks/baselines/bcf-equivalence-38da480c.rds --bitwise
R_LIBS=$LIB Rscript benchmarks/R/multinomial-equivalence.R compare benchmarks/baselines/multinomial-equivalence-80b1c8d4.rds --bitwise
R_LIBS=$LIB Rscript -e 'lintr::lint_package()' && air format --check . && \
  R_LIBS=$LIB Rscript tools/check-rc-codoc.R . && Rscript tools/check-win-drift.R . && \
  Rscript tools/check-lint-rule.R . && Rscript tools/check-doc-freshness.R . && \
  R_LIBS=$LIB Rscript benchmarks/R/mutation-battery.R verify-anchors
```

- Neutral slices: every equivalence scenario reports "identical draws (same RNG stream)", counted against the
  scenario total, no "max |z|" line; the four snapshot files pass unchanged; exit status read per gate, never through
  a pipe.
- S7: after the shifting battery, `Rscript tools/regenerate-snapshots.R`, then `equivalence.R record`, the bcf and
  multinomial records, each new baseline compared without `--bitwise` against its predecessor (all scenarios pass, the
  |z| reported), the exact gates listed under S7 in quick mode, and the MANIFEST rows naming those gates as the oracle.
- The current gaussian baseline is equivalence-5ae9275e.rds on main and equivalence-6c7f075c.rds once S0 lands;
  bcf-equivalence-38da480c.rds and multinomial-equivalence-80b1c8d4.rds until S7 re-records them.

## Totals

| slice | tier | hours (build and gates) |
|---|---|---|
| S12 | engine | 3-5 |
| S2 | engine | 6-8 |
| S8 | engine | 3-7 |
| S11a, S11b | gate-only | 6-8 |
| S3 | engine | 3 |
| S9 | engine | 4-6 |
| S4 | engine | 8-10 |
| S5 | engine | 6-8 |
| S1b | R surface | 2-3 |
| S6 | engine | 10-14 |
| S7 (a to c; d if it joins, about 6 more) | engine, shifting | 22-28 |
| S11c | gate-only | 1-2 |
| S1a | R surface | 2-3 |
| total | | 76-105, plus about 20 for reviews (one engine review a landing at 2 to 4 hours, three sonnet reviews) |

S0's review and timing are its own plan's; S10 is counted under Order 45.
