# engine-abstractions: each question a row loop asks, answered once

Status: PLANNED (dec-B987, with dec-B984 to dec-B986, dec-B988 to dec-B990 and dec-B994). Built in the slices below,
each with its own board item. S0, S1b, S2, S3, S4, S4b, S5, S6, S7a, S7b, S7c, S7f, S8, S9, S10, S11a, S11b, S12, S13
and L1 to L6 are on main; the calls this plan makes are dec-A630, those made building S4 dec-A663, S1b dec-A671, S4b
dec-A670, S3 with S9 dec-A672, S6 dec-A680, L2 to L6 dec-A665, S7a dec-A698, the normal draws that landed with it
dec-A699, S7b dec-A706, S7c dec-A727, S7f dec-A799, S13 dec-A800, S8 with S11b dec-A713, S10 dec-A718 and the further
axes of S11b's cells dec-A719. Amended 2026-12-22 on main b9b4c0b54: the latent draws' slices are ruled in (dec-B1004,
dec-B1009), and [Order](#order) holds one order for this plan's landings, sampler-core-and-family-records (dec-B1006)
and host-neutral-engine. Amended 2026-12-24: S7 takes all five steps of the trial builds (dec-B1030) and is eight
landings, S7a to S7h, whose letters no longer mean what they did (C40 to C52; dec-B1032, dec-B1033, dec-B1035, dec-A685,
dec-A686). Amended 2026-12-27: Gaussian-process leaves are out of the package (dec-B1098), so what a slice on main says
of gp leaves below is what it built then, and no slice still to build has any.

agent: one opus implementer a slice; one opus reviewer a landing who runs the mutants; a sonnet reviewer for the
R-surface and gate-only slices (S1b, S11).
rng: neutral for every slice but the latent draws', S7a, S7d and S7f; the posterior does not move. The latent slices
take other random numbers for the same distributions: L2's exponential in nearly every fit, since the draw of sigma uses
it, the rest in the families they touch; the trees' sum every 100 sweeps moves every longer fit by rounding (landing M).
S7a moves every fit's draws in their last digits, S7d those of single-precision fits, S7f those of variance forests.
window: before 1.0-0 (dec-B987). Engine landings are serial. The baselines are recorded at M and whole again at S7a, then
the scenarios a landing moves at S7d (two) and S7f (four) (dec-A683, C41).
budget: about 321 to 489 agent hours, reviews in ([Totals](#totals)); engine and C code without S7 about 2,900 lines out
and 500 in, about 2,300 of the removal C under src/misc; S7's lines are in its section; tests about 2,200 lines in; the
latent slices apart.

## Goal

Each question the engine's loops over rows ask has one answer in one place: which way a row goes at a split, what
a row's value is and what is done with it, which rows reach which leaf of a tree, how a store is built and which
leaf type a sampler takes. Every case then runs at the speed of the tuned one, the engine's six of dec-B985's eight
gaps are closed (the two in R, survival fits with a sparse matrix and multinomial fits with `subset`, are), the
variance forest uses the mean forest's leaf map and row pass, test rows keep their leaf in each tree as training rows
do (dec-B990), the package's own pnorm is the one pnorm (dec-B986), and checks fail when a new case takes a slow copy.

## Context

### What the code does today

The types are sound: the leaf kind and the stored precision are template parameters, the moves are written once for
every leaf, and the family is a run-time choice (dec-B767). Below them the loops over rows are written once per case:

- **Which way a row goes.** retired: [`Tree::partitionChildren`](../../src/bartcore/tree.hpp) picks among nine arms: two
  go to the C kernels of [src/misc/partition_body.c:1-350](https://github.com/vdorie/dbarts/blob/638ab9ed9a08184f59930f1d6bdd0bcf44520c29/src/misc/partition_body.c#L1-L350) (350 lines of macros included ten
  times, its vector body written twice, compiled per instruction set), one to
  `misc_partitionIndicesSparse` ([src/misc/partition.c:47-68](https://github.com/vdorie/dbarts/blob/638ab9ed9a08184f59930f1d6bdd0bcf44520c29/src/misc/partition.c#L47-L68)), six to
  retired: [`partitionIndicesScalar`](../../src/bartcore/tree.hpp) over
  retired: [`partitionByPredicate`](../../src/bartcore/tree.hpp). A column with any missing value takes the plain loop in
  both directions; so does every factor. Prediction has three more loops in
  `partitionFlatIndicesOver`, and the test rows walk each tree one row at a time
  through `findBottomNodeForRow`. On arm64 at 100,000 rows a factor costs 1.5 to 1.8
  times a number, a missing value 1.2 to 1.3 times, a test row 7 to 12 ns a tree against about 2 for a training row
  (scratch/abstraction-audit/design/findings.md, machine/findings.md).
- **A row's value and its sums.** S0's header, `rowpass.hpp`, writes the sweep's passes and a leaf's sums once
  ([What each slice needs from S0](#what-each-slice-needs-from-s0)). In the sweep one function, `treeFitByRow`, says
  whether a tree's fit at a row is gathered through the leaf map (constant leaves) or read from a dense slab (linear
  leaves). Off the sweep four sites still make that choice by hand:
  [`addTreeFitsToTotal`](../../src/bartcore/chain.hpp), [`subtractTreeFitsFromTotal`](../../src/bartcore/chain.hpp),
  [`forestTreeFits`](../../src/bartcore/chain.hpp) and the dense branch of
  [`rebuildTotalFitsFromTrees`](../../src/bartcore/chain.hpp). They run at setters, restores, the prior draw and warm
  starts. The prior draw ([`drawNodeParametersFromPrior`](../../src/bartcore/chain.hpp)) adds the dense slabs by hand
  as well.
- **Kept or live trees.** Eight replay loops in chain.hpp
  (`predictFromSavedSample`, `predictFromCurrentTrees`,
  their `Multi` twins, the per-forest pair and the variance pair, kept
  (`predictVarianceFromSavedSample`) and live
  ([`predictVariance`](../../src/bartcore/chain.hpp), which only tests/cpp calls)) and three Sampler entries
  ([`predictColumns`](../../src/bartcore/sampler.hpp), `predictPerForestColumns`,
  `predictVarianceColumns`). The variance entry replays kept trees only, and the
  bridge asks for the variances only of a sampler that keeps trees: gap 4. Two kinds of tree and two kinds of data
  meet there. Test rows during a sweep, and at the prior draw, walk live `Tree`s over the store's codes, at seven
  sites, threaded from 65,536 test rows by retired: [`routeTestRows`](../../src/bartcore/chain.hpp) on the C thread
  manager. `predict` replays flattened trees ([`FlatNode`](../../src/bartcore/tree.hpp), a double cut value) over new
  data, through [`DoubleCells`](../../src/bartcore/rowtest.hpp) (raw doubles, missing tested before the cut) or
  [`CodeCells`](../../src/bartcore/rowtest.hpp) (codes against `codeThresholdBelow`), threaded above
  50,000 rows x trees x draws. Linear leaves give a value a row, not a leaf: a test row's fit is
  retired: [`fitForTestObservation`](../../src/bartcore/model.hpp), read from the leaf's coefficients at any time; flattened
  trees go through `addFlatLinearPredictionsBelow`.
- **The variance forest.** [`VarianceForest`](../../src/bartcore/chain.hpp) kept a factor a row a tree until S7f
  (retired: [`factorByTree`](../../src/bartcore/chain.hpp), 8 bytes), which was the only live store of the variance leaf
  values: retired: [`recoverVarianceLeafValues`](../../src/bartcore/chain.hpp) read a leaf's value from its first row's
  slot, and the predictor-mutation rollback restored the state by restoring the partition alone
  (retired: [`repartitionTrees`](../../src/bartcore/chain.hpp)). It formed each tree's residual with two divisions and a
  square root a row (retired: [`formTreeResidual`](../../src/bartcore/chain.hpp)), and its leaf
  ([`ConstantVarianceLeaf`](../../src/bartcore/model.hpp), concept
  retired: [`ScaleLeafModel`](../../src/bartcore/model.hpp))
  walked its rows again each time it was scored, counting a positive-weight row once (w times under frequency
  weights) and adding w r^2. A variance tree cost 2.6 to 3.4 times a mean tree.
- **Linear leaves.** [`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp) reads the
  covariate count from the object at every row.
- **Stores and leaf types.** Of the four Sampler constructors three build a store and the fourth takes one built
  before; the two for several forests and multinomial built it from
  retired: [`denseCreationPredictorSource`](../../src/bartcore/data.hpp), which dropped sparse columns (gap 5). All
  three pass the store per-column cut caps, and several forests take uneven `n.cuts` as one does (S1b, gap 7).
  [`createSamplerOverStore`](../../src/bartcore/factory.hpp) repeats [`createSampler`](../../src/bartcore/factory.hpp)'s
  choice of leaf type without the single and monotone arms (gap 6). The two factories for several forests and
  multinomial, [`createAmplitudeSampler`](../../src/bartcore/factory.hpp) and
  [`createMultinomialSampler`](../../src/bartcore/factory.hpp), keep their own refusal lists (`numVarianceTrees`,
  trials, monotone) beside the helpers the other two call (`varianceForestIsRefused`, `trialsAreRefused`,
  `monotoneConstraintIsActive`).
- **pnorm.** Under R, [`ext_pnorm`](../../src/include/external/nmath.h) is R's `Rf_pnorm5`, which scales through
  `ldexp` several times an evaluation; the non-R build compiles a renamed copy in standalone/nmath. The latent draws
  of the logistic, ordinal, negative binomial and multinomial families evaluate it, 6 to 30 times for a Polya-Gamma
  row drawn one unit at a time.

The evidence: scratch/abstraction-audit/ (the two lenses with their prototypes, and the synthesis),
scratch/hot-loop-audit/ (suspects.md, tables/, patches/) and scratch/path-consistency/ (written-twice.md,
inventory.md).

### What each slice needs from S0

S0 adds `src/bartcore/rowpass.hpp`; its pieces and who builds on them:

| S0 piece | what it is | used by |
|---|---|---|
| `BARTCORE_ALWAYS_INLINE` | forced inlining, behind the gcc/clang guard; since S2 in src/bartcore/compiler.hpp | S2, S3, S4, S7 |
| `forEachBatch<Width>` | the one unrolled loop; gives a consumer its `Lane<index, width>` | S7a, S4 (gathering a leaf's rows) |
| `forEachRow<Stored>(n, value, consume...)` | forms a batch of values, rounds to the stored type, hands each to every consumer; the batch is the consumers' own (`fixedBatch`) | S7a, S7f; S7d takes it a block at a time |
| `GatheredFit`, `DenseFit`, `ResidualRolled`, `ResponseLess` | a row's value | S4b (a test-row twin); S7f adds a multiplicative sibling |
| `StoreRow`, `WarmRows`, `AddToLeaf<kind, Sums>{leafOf, weights, sums}` | what is done with a value | S7a (`leafOf` becomes a functor; a third `LeafSum`); S7c (`WarmRows` goes with the lists); S7f (a count vector in place of the weights) |
| `LeafSum`, `RowWeights<kind>`, `withRowWeights` | which sums a pass takes, chosen once from the weights | S7a, S7f |
| `LeafBanks<kind>` (`count = 4`) | the one owner of the bank count; a node's sums of one kind share a slot | S7a sets the count, by stored type and processor (C40); S7d closes a block, in single |
| `LeafRuns<kind>`, `gathersInRuns<kind>`, `gatherInBanks` | on arm64, unweighted sums run in registers and reach the banks with the same bits; the one place a platform chooses | S7a removes it (C40) |
| `RowSums`, `sumRows` | a leaf's sum w and sum w z, in fives | S7a (the one order); S7f's leaf scoring; S8 deletes what they replaced |

S3 adds a forced-unroll macro, `BARTCORE_UNROLL`, beside `BARTCORE_ALWAYS_INLINE`.

### Work beside this plan

- **host-neutral-engine** has two halves, both on main. Its bridge half (S2a, S2b) splits the
  bridge and adds src/sampler_build.cpp, where the refusals of sparse predictors and test predictors
  with several forests and multinomial then live, and where the bridge calls
  [`createSampler`](../../src/bartcore/factory.hpp) and [`createSamplerOverStore`](../../src/bartcore/factory.hpp). S1b,
  S5 and S6 edit those files, so they follow that half, not the header stage (S3), which none of them needs. It touches
  tests/cpp/Makefile beside the `r-math-symbols` target.
- **sampler-core-and-family-records** (dec-B763, dec-B767) is before 1.0-0 and before the header stage (dec-B1006). It
  and this plan share no function but those counted under [Order](#order).
- **cpp-tests-engine-once**: on main. tests/cpp compiles the engine's samplers once, in engine.cpp; S11b's counters
  build is a second program (C30).
- **speed-peer-analysis** (Order 32.4, dec-B991, dec-B992) has reported: its five steps are S7 (dec-B1030). Of its other
  proposals, bartz's scoring is board item bartz-scoring, after 1.0-0 by the maintainer's word ("eventually"); binned
  predictors were not proposed; the mix of moves went to the mixing study (dec-B1003).
- **total-fits-rounding-fault** (Order 56, before 1.0-0): every 100th sweep sums each forest's trees
  ([`totalFitsSumInterval`](../../src/bartcore/chain.hpp)) in place of
  [`finalizeTotalFits`](../../src/bartcore/chain.hpp). It moves every fit of 100 sweeps or more by rounding, so it landed
  with the latent draws, in M (dec-A679). S7a keeps the choice between the two where the sweep makes it.
- **setdata-sparse-predictors** (Order 43.7, dec-B1037, before 1.0-0): `$setData` takes sparse predictors. Its engine
  half, in the store, landed on 2026-12-25 (dec-A688, pull request 185), before S7a, so that S7c's bitwise gate covers
  it. Built: a creation and a replacement read their predictors through one
  [`ingest`](../../src/bartcore/data.hpp), and [`setData`](../../src/bartcore/sampler.hpp) takes two predictor views.
- **cheaper-normal-draws** (Order 32.45): published exact normal draws change every draw, so they were tried before S7a
  recorded. They paid and landed with S7a, in commits of their own (dec-A699): normals by the ziggurat, and the truncated
  normals of probit, ordinal and aft from strips.
- **one-thread-mechanism** (dec-B765) is a slice here, after S4 and before 1.0-0:
  [S13. One way to run threads, then the cutoffs](#s13-one-way-to-run-threads-then-the-cutoffs).
- **composition-matrix-disagreements** (Order 41.5): resolved. benchmarks/R/composition-matrix.R passes, and
  exact-gates runs it on every change to the package, so S11b can lean on it (C31).

## Decision

Ruled by the maintainer (each changes what a user sees):

- **D1. What `test =` returns on a fit with `forest()` terms (S5), ruled (dec-B988).** With test rows, a fit of
  several forests carries `yhat.test`, the combined fit on the scale of `yhat.train` (equal to
  `predict(fit, newdata, type = "bart")` for the same draws), and each forest's fits at the test rows, in the shape
  `forestFits` has at the training rows; `extract(type = "forest", sample = "test")` returns them, and its refusal
  goes. A new `keepForestFits = TRUE`, in `dbartsControl` and `bart` beside the other switches, keeps or drops each
  forest's fits at training and test rows alike; `keepTrainingFits = FALSE` drops everything kept per training row,
  each forest's fits included (main keeps them; never released); `keepFits = FALSE` still drops every per-row
  result. The sampler's own `$predict` returns the combined fits where it now refuses (`$predictForests` keeps
  giving the per-forest fits). The cost, stated in the help: each forest's test fits take the forests' count times
  the combined test fit's memory (1,000 draws, 10,000 test rows and 2 forests: 160 MB beside 80 MB), and one
  argument more. The alternatives were the combined fit only, with each forest's from `predict`, and one argument
  naming what to keep (`keepFits = c("train", "test", "forests")`).
- **D2. The stored test-row leaf map, before 1.0-0 (S4b), ruled (dec-B990), and its memory stated in the help
  (dec-B994).** The engine keeps, per chain, each test row's leaf in each tree, rebuilt when a tree changes, when the
  test rows are replaced and when a state is restored, and the test fits are formed from it. It is scratch, derived
  from the trees and the test rows, so it moves no draw. The cost: 4 bytes a test row a tree a chain (80 MB a chain
  at 100,000 test rows and 200 trees), its tests, and S4b's hours. S4b updates the Memory section of
  `?dbarts-package` in the same landing. The alternatives were the map after 1.0-0, and for the help: nothing said, a
  pointer from `bart`'s `x.test` as well, and an argument that drops the map.
- **D3. The latent-draw audit's speed changes, ruled in whole (dec-B1004), with its clean-up before 1.0-0
  (dec-B1009):** [The latent draws' slices](#the-latent-draws-slices).

Settled by the coordinator (dec-A624):

- **Thread cutoffs.** After S4, the two thread cutoffs are re-measured and the measured defaults adopted, wherever a
  default is written, with no NEWS line, since neither control was in 0.9-34 (S13, C37). The maintainer's dec-B1150 took
  both out instead, for one rule.
- **Monotone leaves on the fold path.** No R door reaches a fold with a monotone constraint, so S6 builds no arm for
  it and pins the refusal.
- **bench-sampler** runs once a landing, not once a slice.
- **The per-forest test element is named `forestFits.test`,** after `yhat.test` (S5).

Settled here, each with its alternative. C1 to C14 answer the synthesis's calls I1 to I14
(scratch/abstraction-audit/synthesis/decisions.md); where the call here differs, the synthesis's form is the
alternative.

- **C1 (I1). Values stay pure; every write is a consumer's; `LeafBanks` owns the bank count, and scoring in place
  uses it.** Alternative: a value that writes a second array as it is formed (the design lens's `ProductRolled`).
  A prototype that named its banks by hand silently dropped four of eight.
- **C2 (I2). The variance roll stores r = (w / c) e^2 / s^2 of the other trees and multiplies it in
  place,** one array restarted each sweep, **and the variance leaf sums it against its own count vector c:** c = 0
  for a zero weight, 1 for a positive precision weight, w for a frequency weight (r = 0 where c = 0). The node pair
  (sum c, sum c r) is then today's (n, ssr) of `ConstantVarianceLeaf::accumulate`. Alternatives: the synthesis's
  r = w e^2 / s^2 summed with the weights, as `AddToLeaf` sums, which counts sum w where today counts rows, and under
  frequency weights puts w into ssr twice; or a precision array plus the squared-residual array, one stream more.
- **C3 (I3). One combined pass at every row count.** S0's timing holds the cells the synthesis asked for: at double,
  two passes gain 1 to 2 percent unweighted and 4 percent weighted at 5,000 rows on both machines, and lose from
  20,000 rows on, by up to a third. That is too little for a second path every weighted, stored and leaf kind would
  have to be tested on. Alternative: a cutoff between 5,000 and 20,000 rows, which under S7a's one order would move no
  draw.
- **C4 (I4). One portable block-mask partition loop; the NEON and AVX2 partition kernels go, with no per-ISA mask
  function.** Block width 32 or 64 is chosen by S2's sweep timing on both machines: 64, since 32 loses on x86
  (dec-A658). Alternative: a dense-numeric mask
  chosen by instruction set. Loop alone on x86, AVX2 wins only near 200 rows (1.27 against 1.33 ns, 1.44 against
  1.72). If numeric at 200 rows still loses more than 2 percent on x86 at both widths, C4 flips to that
  alternative, a dense-numeric mask in src/misc chosen by instruction set behind the row test (src/bartcore stays
  free of intrinsics), and the reviewer sees the figure before it is built.
- **C5 (I5). Sparse columns take the plain two-pointer loop, chosen by the row test's type, written in
  C++ over the row test; `misc_partitionIndicesSparse` ([src/misc/partition.c:47-68](https://github.com/vdorie/dbarts/blob/638ab9ed9a08184f59930f1d6bdd0bcf44520c29/src/misc/partition.c#L47-L68)) goes with the rest of the C
  partition files.** It is the same pairing as
  retired: [`partitionByPredicate`](../../src/bartcore/tree.hpp) (each swaps the k-th misplaced row from the left with the
  k-th from the right). A portable bit count for
  [`SparseColumnData`](../../src/bartcore/data.hpp) is timed in S9: it moves no draw, and at R's x86
  baseline `std::popcount` is a library call in every sparse read (machine lens). The read,
  `SparseColumnData::at`, is inlined by order: gcc 13 on x86 otherwise left it a call, for one end of the loop under a plain cut and for both
  under a categorical split or one sending missing values left. Under a plain cut that end
  took 5.9 cycles a row to the C function's 4.5 and a `sparse5` sweep 1.11, 1.15 and 1.17 of main's at 200, 5,000 and
  100,000 rows. Inlined, the sweep takes 0.98, 0.99 and 0.99 (upper ends 0.986, 1.013 and 0.991). Blocks with the
  read inlined were slower than the plain loop on that cell at all three sizes (dec-A658). The two loops end
  differently in form, so S2's permutation test runs the C function as an oracle on
  the commit before it is deleted. Alternatives: the synthesis's, keeping the C function, a copy for no reason, and
  the bit count after 1.0-0.
- **C6 (I6). Test rows are routed by blocks through the row test (S4), and a stored test-row leaf map is kept as well
  (S4b, D2).** The machine lens's prototype, one round: at 100,000 training and 100,000 test rows a
  sweep takes 83.1 ms on x86 today, 25.8 with block routing and 13.9 with the map (arm64 101.0, 25.8 and 15.9;
  13.3 with no test rows). Alternative: the synthesis's, block routing alone.
- **C7 (I7). The AVX add file stays;** a portable batch is 20 percent slower at 1,000 elements and gcc does not
  vectorize the plain loop at -O2. **The SSE2 add file goes** (S8): it is the plain C file's source, unrolled by 4,
  compiled with a flag that is the x86-64 baseline; its one difference is that the plain file returns early on a
  zero multiplier, which S8 checks no engine caller reaches with a non-finite vector. **The NEON add file is timed
  in S8** against the plain loop on arm64 (benchmarks/kernels, 200, 1,000 and 100,000 elements) and stays only if it
  gains at least 2 percent at a size the engine calls it with. Alternative: drop all dispatch.
- **C8 (I8). The covariate count is a template parameter for 1 to 4 with one general body, under a forced-unroll
  macro;** without it gcc is 10 percent slower at 3 covariates. Alternative: locals under a run-time count, which gain
  nothing.
- **C9 (I9). The store build lands in S6, after host-neutral-engine's bridge half and sampler-core-and-family-records.**
  If those are not on main when S4 lands, the one-call fix (the two constructors read
  [`creationPredictorSource`](../../src/bartcore/data.hpp)) lands alone with gap 5's tests, edited where the bridge
  then has its refusals. Alternative: the one-call fix first in every case.
- **C10 (I10). Several forests' test rows are built on S4's routing,** not as a standalone 150 lines, the
  alternative.
- **C11 (I11). The loop audit's arms:** arm 1 is in S0; arm 2 is rebuilt on the row test in S7a; arms 4
  and 6 and the prefetch hint are S9; arm 7 is S10 under Order 45; arm 5's pnorm half is S12. **Arm 3 (the weight
  total read from the node when the weights are the data's own) and arm 5's `pow(x, 1.5)` half go to S7:** both move
  draws. The node's weight sum is taken in another order than the pass's banks, and in the Polya-Gamma series a moved
  bound can flip an acceptance. Alternative: the synthesis's, arm 3 in S9, which would move weighted fits outside the
  one landing.
- **C12 (I12). S2 is neutral.** The block loop keeps today's pairing, and the root's rewrite to the identity order
  applies exactly where it does today (a dense numeric column with no missing value). Fits with missing values do not
  move: equal hashes in both lenses, both machines. Alternative: treat S2 as shifting.
- **C13 (I13). The checks are S11 as written below.** Each refused cell of docs/design/feature-matrix.md carries its
  reason, and benchmarks/R/composition-matrix.R, which pins every refusal's words against that file, fails on a
  refused cell with no reason (S11b). The check against `std::is_same_v<ResidT` outside the two static assertions
  lands with S2: S0 leaves only the two assertions. Alternative: the synthesis's, a source check that every refusal
  string names a ruling, which would put process history into code comments, and all checks after S7.
- **C14 (I14). No intrinsics and no template on the family anywhere in src/bartcore;** the one hand unroll is
  `forEachBatch`. S11 checks it. Alternative: a mask function by instruction set inside the engine, or a family
  template, which multiplies the instantiations.
- **C15. The count of sum banks is C40's:** in double four on x86 and eight on arm64 (dec-B1035). Alternative: one count
  for every machine.
- **C16. The linear leaf's register accumulators (linear-leaf-sums-accumulator, Order 58) are not built:** S3's first
  timing was to decide, and they lose on x86. The item closes (figures under
  [S3. The leaf-covariate count fixed at compile time](#s3-the-leaf-covariate-count-fixed-at-compile-time)).
- **C17. The pnorm file moves into src/external and both builds compile it** (S12). standalone/ is excluded from
  the package tarball (.Rbuildignore), so the non-R copy there cannot be the R build's file. Alternative: compile
  standalone/nmath/pnorm.c from the R build's Makevars, which reaches outside src/ into a directory the package
  tarball does not carry.
- **C18. S12's grid gates in tests/cpp as test_nmath.cpp gates today (bitwise on the reference host, a relative 1e-13
  elsewhere), and a tinytest compares the package's pnorm with R's on a smaller grid through an internal entry,**
  so every `R CMD check`, CRAN's platforms included, runs it ("a test against R's pnorm on a grid at every build",
  dec-B986). Alternative: tests/cpp alone, which CRAN never runs.
- **C19. The variance leaf values become a per-node table, state as the mean forest's leaf table is; the leaf map
  is scratch** (S7f). Today the per-row factors are the only store of those values, so they cannot be dropped
  without one. Alternative: keep the per-row factors beside the map, 8 bytes a row a tree, which keeps the stream
  S7f exists to remove.
- **C20. The replay's combiner is a callback on (leaf, rows, count),** so linear and gp leaves, which give a value
  a row, use the same replay (S4). Alternative: an `Add{out}` of a leaf value, with those leaves keeping a hand
  walk, which would be the next copy.
- **C21. The four factories share one refusal function; the two for several forests and multinomial do not go
  through the leaf chooser,** because each has one leaf type and one stored type, and a chooser with one arm
  chooses nothing; they join it when a second leaf or storage reaches them (S6). Alternative: all four through
  `withLeaf`, with a one-arm instantiation for two.
- **C22. Whether the two sums of squares the engine calls (`misc_computeSumOfSquaredResiduals` and its weighted twin,
  once a sweep) fold into the total-fit pass is timed in S7a,** on x86. They fold if
  it gains at least 2 percent; otherwise they stay in C and the figures are recorded here. Alternative: no
  timing, a pass a sweep being little against the trees' passes a tree.
- **C23. A tree's test map is rebuilt when it is read, not when the tree changes:** each tree carries a stale mark,
  and a sweep that records test fits rebuilds the marked trees' maps through S4's routing, with a combiner that
  writes each row's leaf (the prototype's form, which re-routed only trees whose step was taken). Test fits are
  formed only on recorded sweeps, so burn-in and thinned sweeps rebuild nothing. Alternatives: rebuild after each
  accepted move, which does the work on sweeps that never read it; or re-route only the moved node's test rows,
  which needs each leaf's list of test rows, a second partition to keep current.
- **C24. Which sites mark the map, conservatively:** a step taken on tree t (any leaf kind, as the prototype
  marks), and every site that rewrites tree t outside the moves (for constant leaves, the sites that call
  retired: [`rebuildLeafOf`](../../src/bartcore/chain.hpp) or set retired: [`leafOfStale`](../../src/bartcore/chain.hpp); for linear
  and gp leaves, the same sites, which have no training map), mark tree t's test map; `setTestPredictor` (all
  columns or one), `setTestPredictorAndOffset`, `setData`, `setCutPoints`, a `setPredictor` that moves cut points,
  `setState`, warm starts and a resized test set mark every tree; `setTestOffset` marks none. Some marks rebuild a
  map that did not change (a training row moved, the tree did not), at the cost S4 alone pays for every tree on
  every recorded sweep. Alternative: mark only where a tree's structure, a rule or the test codes change, which
  rebuilds less and turns one missed site into a wrong test fit. The debug check of S4b catches a missed mark in
  tests/cpp either way.
- **C25. The off-sweep sites that choose gathered or dense by hand are folded in S4b:** the four of
  [What the code does today](#what-the-code-does-today) and the prior draw's two dense adds take S0's `treeFitByRow`
  and a consumer, and the test map adds its test-row twin, so a tree's fit at a set of
  rows through a map is chosen in one place for training and test rows. Alternatives: S9's small fixes, which share
  no code with it; or a board note after 1.0-0, which leaves the copies.
- **C26. S4b's hours are one estimate where the others are the larger of two** (10 to 13, and 1 to 2 for the sites of
  C25). Alternative: scale it by the 1.6 to 1.9 times the second estimates ran over the first, 18 to 28.
- **C27. The latent draws' neutral slice (L1) landed alone; the ones that move draws (L2 to L6) land on their own,
  before S7, with the trees' sum every 100 sweeps (dec-A683).** They were built and reviewed while S7 waited for trial
  builds; the branch would have drifted. The price is a second re-record, at S7. L7 still follows S7 (dec-B1009).
  Alternative, the call until 2026-12-24: L2 to L6 join S7, so draws move once.
- **C28. One leaf's rows are summed as the pass sums them** (S7a, C40). Alternative: four lanes by list position.
- **C29. A gp leaf's test fits are formed in its own tree's step; every other leaf's are gathered once, after the
  forest's last tree** (S4b). The gp leaf's test-row weights live in buffers the next tree's draw overwrites. Each test
  row takes its additions in tree order in both. Alternative: gather every kind in the tree's step, one path, which
  touches the test rows' totals once a tree where one pass over four trees at a time touches them a quarter as often.
- **C30. The path counters are a separate tests/cpp program** (S11b). `BARTCORE_PATH_COUNTERS` changes inline engine
  functions, so objects built with it and without it may not be linked together. Alternative: compile all of tests/cpp
  with it, which tests an engine no one ships.
- **C31. composition-matrix-disagreements is resolved before S11b.** Done: composition-matrix.R passes. It failed on
  five cells, so it could not tell a lifted refusal from a broken one. Alternative: S11b resolves it, in the landing
  that adds a rule to the same script.
- **C33. The clean-ups of dec-B1006 go beside the engine line, not before it** ([Order](#order)). S4 waits for S2 alone;
  if K2 merges first, S4 converts the five predict functions the two share in its rebase, about an hour. S6 waits for K2,
  by choice: nine one-line sites otherwise. Alternative: S4 after K2, which saves that hour and holds the longest
  chain for up to 7.
- **C34. The Sampler constructors install the creation mask themselves in S6,** and the bridge's second installation
  goes. Today a constructor reads the mask for the scale and the leaf's numbers and R installs it after. S6 writes the
  constructors' shared part once. Alternative: in sampler-core's fold (SC2), which touches the class's boundary and not
  its constructors' bodies, so S6 would write the lines again.
- **C35. The 24 places that spell `L::hasVectorParams || L::hasFunctionParams` (14 in chain.hpp, 10 in sampler.hpp), and
  the 9 that spell its reverse, take `CovariateLeafModel` in S4b, as a commit of its own.** S4b touches the most of them:
  the sites that rewrite a tree outside the moves, which it marks. No draw moves. Alternative: each slice converts the
  lines it touches, which leaves some.
- **C36. The bridge half (S2a, S2b) of host-neutral-engine merges once it is rebased, reviewed and gated, ahead of the
  header stage** ([The bridge half merges first](#the-bridge-half-merges-first)).
- **C37. The thread cutoffs are re-measured in one landing with one-thread-mechanism** (S13), after S4 and, for the last
  figures, S4b: both change what a row costs at that site, and the cutoffs measured on the old threads would be stale
  once the threads change. Alternative: at S4's end, and again when the threads change.
- **C39. S11b builds the 160-cell grid;** each further axis comes with the slice that reaches it. Alternative: all of
  them in S11b, 3 to 4 hours for cells that wait on later slices. Done otherwise: the slices before S8 landed without
  their axes, which came together after it, on main at 48dee9d6e (dec-A719).
- **C40. One order for every leaf sum, settled first (S7a):** by row number mod W, whatever loop, processor or leaf
  count; in single by blocks of 1,024. After it the map, the lists and the vector loops move no draw. W is ruled
  (dec-B1035): in double 4 on x86 and 8 on arm64, in single 8, in the reference build 8 throughout; S7a times 8 on x86
  in whole fits and takes it there too if it costs under 2 percent. Alternatives: 8 everywhere; or the trial's, where
  each loop has its order, so limits and processor choose the draws and each later step owes a re-record and a posterior
  check.
- **C41. Eight landings, three of which move draws,** where dec-B987 had one. The price: S7d and S7f record two and four
  scenarios again, about an hour each beside S7a's 6 to 8. Alternatives: one landing of about 5,000 lines, whose neutral
  parts could not be checked to the bit against main; or S7d and S7f joined to S7a, which holds it back by 27 to 41
  hours.
- **C42. The map widens to four bytes, not two,** whole and for good. A tree past 256 nodes is rare, and one wide form
  is one form to test. Alternative: two bytes between, a third instantiation of every row loop.
- **C43. Loops by processor are C files in src/misc;** C14 stands. The AVX2 ones are chosen by simd.c's table; the
  16-row scan needs only what every x86-64 and arm64 processor has, so no flag and no choice. Alternative: the trial's,
  templates in src/bartcore with target attributes.
- **C45. The reference build runs the plain loops alone,** the oracle of the others. Alternative: it runs both.
- **C46. A setter that may be refused routes rows twice, once to count and once to write** (S7c), and `setPredictor`
  touches only the trees a moved column can change (S7a). Alternative: every tree of the first forest, as today, twice.
- **C47. Lists go for every leaf kind,** linear and gp among them, in S7c. Alternative: constant leaves alone, as in the
  trial, which keeps a second form of every move and a second path through every setter.
- **C48. The vector pass is one loop,** by number of leaves alone, and in double it is built only if a sweep gains 2
  percent. Alternative: roll, then sum, slower in every case timed. (C44, limits from the count of registers, is
  withdrawn: a timing sets them, and they move no draw.)
- **C49. arm64 runs the plain loops until S7g,** which times the eight-row loops in single and in double over the
  repaired plain code and keeps each form where a sweep gains 2 percent (dec-B1030: "only if it is faster there"). S7g
  is in 1.0-0. Alternatives: S7e waits for arm64; or the plain loops in double for good, though the trial's double loops
  gained 2 to 7 percent.
- **C50. `storage = "single"` is taken by every model with constant leaves, monotone ones included, before 1.0-0
  (S7h),** ruled (dec-B1032), with no cutoff by timing; a family that does not give double's posterior stays out.
  Alternatives: a cutoff at 0.90 of double's time; or gaussian and Student-t fits alone, as today.
- **C51. A pass reads its batch's eight ids as one 8-byte word** (S7b), on every processor where that is no slower.
  Alternatives: a load an id, which costs a Mac 3 to 5 percent of a sweep; or 4 bytes a row on arm64, slower than the
  word and with none of the memory saved.
- **C52. S7c lands on arm64 if a default fit there is no slower than before S7,** ruled (dec-B1033), not if it is no
  slower than S7b. Alternative: lists kept on arm64, a second form of every move and setter (C47) and four times the
  memory. If the lists must stay on Macs, a user gets a logical beside `storage`, as ranger's `save.memory`, designed
  then.

## Constraints

- Default draws stay bitwise in every slice but L2 to L6, the trees' sum every 100 sweeps and S7a; M and S7a move them,
  once each. S7d and S7f move the fits they name and no other. The bitwise gates are the reference build's (arm64); x86
  hashes are printed beside the timings and a difference goes to the reviewer, but they are not a landing gate (dec-B769).
  The bench rule below follows this.
- Engine code stays R-agnostic, Doxygen in the LLVM house style; no intrinsics in src/bartcore; no development-build
  state objects are owed (compatibility is owed to 0.9-34 only).
- A row whose fit, total or variance moves outside a sweep is marked for the latent draw
  (retired: [`markRow`](../../src/bartcore/model.hpp), `markEveryRow`); a slice that rewrites such a site keeps its marks, and
  marks no row whose value is bitwise unchanged.
- Out of scope: what [Engine work not in this plan](#engine-work-not-in-this-plan) lists, with who placed each.
- Every user-visible message follows dec-B920 (plain words, base R's messages as the model).

## Order

One order for three plans. SC1 to SC3 are sampler-core-and-family-records.md's
([Slices](sampler-core-and-family-records.md#slices)); G1 and G2 are the two halves of host-neutral-engine
(its plan is host-neutral-engine.md). Hours are what the work is expected to take, its review and fix round in, from what like slices took
([Totals](#totals)); time spent waiting for the x86 box or an idle laptop is not in them. "By choice" marks a wait no
code asks for.

| landing | what | tier | draws | waits for | hours |
|---|---|---|---|---|---|
| A, B | S0; S11a bench-cells.R | | | on main | |
| C1 | S2 row test | engine | none | on main | |
| E1 | S4 replay and routing | engine | none | on main | |
| M | L2 to L6, and the trees' sum every 100 sweeps (total-fits-rounding-fault) | engine, shifting | nearly every fit, once (L2's exponential, which the draw of sigma uses) | on main | |
| I1 | S7a one order for the sums, scoring in place, the small fixes | engine, shifting | every fit, once | M | 40-56 |
| I2 | S7b the map in one byte | engine | none | I1 | 8-12 |
| I3 | S7c no stored lists | engine | none | I2 | 27-42 |
| I4 | S7d single precision throughout | engine, shifting | single-precision fits | I1; I3 by choice | 9-14 |
| I5 | S7e eight rows at a time, x86 | engine, build flags | none | I3, I4, C2 | 18-27 |
| I6 | S7f the variance forest | engine, shifting | variance-forest fits | on main | |
| I7 | S7g eight rows at a time, arm64 | engine | none | I5; an idle laptop | 8-15 |
| I8 | S7h `storage = "single"` for more models | engine, R surface | none that runs today | I5; I6 for fits with a variance forest; I7 for its help | 22-32 |
| L7 | one function per family's latent draw; the shared layer | engine | none | I6, I8 | 3-6 |
| G1 | the bridge half: S2a, S2b rebased, and dec-B983 | engine | none | on main | |
| K1 | SC1 the records | engine | none | its engine half nothing; its bridge half G1 | 5-7 |
| K2 | SC2 the fold, SC3 core and capability object | engine | none | K1 | 7-11 |
| G2 | the header stage S3, then its ports S4 and records S5 | engine, C header | none | on main | |
| L1 | the Polya-Gamma unit draw's two cheap tests | engine | none | on main | |
| D | S12 pnorm; S3 covariate count; S9 small loop fixes | engine | none | on main | |
| C2 | S8 src/misc; S11b source check, cell test, refusal reasons | engine (S11b gate-only) | none | on main | |
| H1 | S1b per-column n.cuts | R surface | none | on main | |
| H2 | S6 store build and leaf chooser | engine | none | on main | |
| E2 | S4b test-row leaf map, the off-sweep sites, `CovariateLeafModel` (C35) | engine, with help text | none | on main | |
| E3 | S13 one way to run threads (dec-B765), then the thread cutoffs | engine | none | on main | |
| F | S5 several forests' test rows | engine, R surface | none | on main | |
| J | S11c cost table | gate-only | none | S11b; its bounds are recorded after I5 and I6 | 2-4 |
| - | S10 R per-call costs | R surface | none | with Order 45 | Order 45's |

- **Four lines start on the first day, one agent each:** the engine line (S2, S4, S7, L7); the header line (G1 with
  SC1's engine half beside it, SC1's bridge half, K2, G2); the side line (L1, S12, S3, S9, S8, S11b, then L2 to
  L6, landed as M); and total-fits-rounding-fault, then S1b, S6, S4b, S13, S5 and S11c as what each waits for lands.
  Merges are one at a time (dec-B987).
- **S7 takes two lines from S7c on:** S7d, S7e and S7h in one, S7f in the other. S7g runs beside S7h, and 1.0-0 waits
  for both. S7h's variance case waits for S7f. S7f and S7d touch the pass's file in different functions; whichever is
  second rebases.
- **The longest chain** is the engine line, S2, S4, S7a to S7e, S7h, L7: 163 to 243 hours, S2 and S4 of it done. S7g, 8
  to 15, is beside S7h and does not lengthen it if the laptop is idle by then. The header line is 39 to 55, L1 to L6
  with S12 and S9 before them 54 to 75, S2, S4, S4b and S13 66 to 92.
- **What sets the pace.** The dependencies of that chain, not the number of agents: all rows come to 360 to 544 hours,
  90 to 136 for four at once. At most four agents run, builders and reviewers together, and the reviews of one slice are
  serial; both are in the figures. The first stretch is the exception: all four lines are full until K2 is in. A timing
  on the laptop needs the other agents idle, so slices are timed in turn and the timings kept together.
- **bench-cells' arm64 control** needs an idle laptop once before any slice is judged on arm64 timings.
- S12 and S3 need no row slice and start at once; D is one landing to save serial reviews and CI cycles (README, "Process
  by risk", batches small engine items). It rebases one hunk of tests/cpp/Makefile against G1's.
- S11b is written against S2's types and S8's tree and reviewed at the gate-only tier.

### What each order writes twice

Functions one slice writes and a later one rewrites, counted by reading both plans against main and the header branch.

| pair | this order | the other order |
|---|---|---|
| the bridge half (G1), the records' bridge half (K1) | 0 | 22: 13 on main that G1 moves or replaces, 9 of them moves (5 with the body unchanged), then 9 with tests of their own in its rebase; 2-4 h |
| K1 and K2, the header stage (G2) | 1, `dbarts_sampler_family` | not open (dec-B1006) |
| K2, S4 | 5, the predict entries, by whichever merges second; about 1 h | the same |
| K1 and K2, S6 | 9 one-line sites in the factories; 1-2 h | 0, and the header waits for S6 |
| K1 and K2, S5 and S1b | 1 each | 1 each |
| K1 and K2, with S2, S3, S8, S9, S12, S4b, S7, L1 to L6 | 0 | 0 |
| K1, S7a's third weight sum | 0: S7a reads the record | 1 |
| S7a, S7f | the variance forest's use of the lists stays through S7c: one type kept two landings longer | S7f before S7c: its map written on four bytes, then on one |
| S6 and S1b, the header stage | one hunk of sampler_build.cpp for whichever is second | the same |

### The bridge half merges first

An agent's call (C36), for the ledger. dec-B494 merges a feature once it is complete, and host-neutral-engine's plan has
one merge, after its header stage. Its bridge half is built and reviewed, moves no draw and is complete in itself: one
list of creation checks for R and C, in files the slices below edit. Precedent: dec-B993, the exact part of the
approximate draws.

- (a) The call: G1 merges once rebased, reviewed and gated. It costs one merge and one pull request more, a review of the
  rebase, and types with no C caller, in src/spec_internal.h, until the header stage.
- (b) Alternative: SC1 to SC3 are built on its branch and all merge with the header; 4 to 6 hours of rebases and gates,
  and S5, S1b and S6 branch from it or wait for G2.
- (c) Alternative: SC1 to SC3 go to main first; 2 to 4 hours of conversions done twice, and S1b and S6 wait.

A package that links to dbarts sees no change. What a user can meet, every item settled before this plan (calls of
host-neutral-engine's plan; the critique ran the branch, main and 0.9-34):

| a call | main | with G1 | settled by |
|---|---|---|---|
| `xbart`, a control's `n.thin` set by hand to 0 | runs, a meaningless loss (0.9-34 runs too) | refused | call 80, dec-B983 |
| `$setControl`, the same | taken, meaningless draws (0.9-34 too) | refused | dec-B983 |
| `xbart`, `sparseDensityThreshold` set by hand to 2 | runs | refused | call 80, dec-B983 |
| any fit, another slot set by hand to what the engine cannot run (a missing test value in a column with none in training, an infinite `leaf.scale`) | runs | refused | call 80, dec-B983 |
| `xbart`, `storage` set by hand to an unknown value | runs | refused | call 89 |
| two setters given a test frame of no rows with factor and sparse columns | refused, for a wrong reason | taken | call 75 |
| a sparse factor container written by hand with over 65,535 levels and a reference past them | taken under another reference, or refused | refused; `sparseFactor()` refuses on both | call 73 |
| split probabilities on a fold over some of the columns (no public route) | reads the wrong columns' | refused | call 90, dec-A620 |

## Slices

Batteries, used below by name (exact commands under [Verification](#verification)):

- **Neutral battery** (dec-B1014): `tools/local-checks.sh` once, on the reported commit (the whole suite in one process,
  tests/cpp). GitHub runs the rest and nobody repeats it (dec-B1017; [CI](README.md#ci) describes what is built today):
  before the merge the package check on Linux and Windows, lint, the check that draws have not moved, the exact gates,
  the C++ tests and one memory check; nightly valgrind, the other memory check, the Mac and the statistical comparison.
  A builder runs a compare below while working where it helps.
- **Shifting battery**: the neutral battery's tests, then the snapshot files regenerated by replaying whole files,
  the three equivalence baselines re-recorded with their MANIFEST rows naming the oracle (rule P17), the new
  baselines compared in statistical mode against the previous ones, and the exact gates named in the slice.
- **Bench rule**: [bench-cells.R](../../benchmarks/R/bench-cells.R) (S11a) on both machines, main against the branch,
  arms alternated by process; x86 the minimum over 5 rounds, arm64 the median over 9 (its minima move with the clock),
  read only after a run of one library against itself on an idle laptop has covered 1. The audit measured up to 5
  percent between runs of one library on the laptop, so a cell is judged on the interval bench-cells.R prints for B/A
  (from the paired rounds), not the point: a named cell passes when the interval's upper end is below 1.02, a target
  cell when it is below 0.98 (`bar=0.98`); the script prints the verdict, and benchmarks/README.md states the rule for
  a line that straddles its bar. The lens figures are expectations, not bars; a target cell that gives less than half
  its expected gain goes to the reviewer with a profile. For neutral slices the fitted-value hashes equal main's on
  arm64; x86 hashes are read, not gated (Constraints).
- **bench-sampler**: once a landing that touches a sweep (C1, D, E1, E2, H2, I), not once a slice: bench-sampler.R
  compare against the current baseline on a quiet laptop, maintainer-run. When the run shows a sweep faster, its CSV
  becomes the baseline (a MANIFEST row), so a later landing is not compared against a slower main; the baseline on main
  today is bench-sampler-f57a7782.csv, recorded after M.

### S12. pnorm: the package's own, the one pnorm

Built 2026-12-23; the builder's calls, which differ from the text below in `pnorm_both` (private to the file) and the
symbol checks (one rule for the name `pnorm5` under any prefix), are dec-A662. Timed on x86
(scratch/own-pnorm/x86-result.log): ordinal 0.878 of the time before, the other five cells level.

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
  R's license header; add it to src/external/Makefile, which the Windows build shares, and to tests/cpp/Makefile's
  `SA_EXTERNAL_SOURCES` and its `clean` recipe, which lists files by name. (2) nmath.h: one `ext_pnorm`. (3)
  standalone: prefix.h maps `pnorm5` and `pnorm_both` to the package's names so the copies of pt.c and pgamma.c call
  the one pnorm; the standalone build compiles src/external/pnorm.c; standalone/nmath/README says pnorm lives in
  src/external. (4) tests/cpp/Makefile: `R_MATH_NAMES` drops `Rf_pnorm5`; `r-math-symbols` fails if dbarts.so
  imports `Rf_pnorm5` or defines any `pnorm5` but `dbarts_pnorm5`; `standalone-math` fails if the standalone library
  defines `dbarts_nmath_pnorm5`. (5) test_nmath.cpp's pnorm rows compare `dbarts_pnorm5` with libR's, adding
  points a few ulps either side of 0.67448975, sqrt(32), 8.2924 and 38.4674 and of each `trunc(16 x)` step in
  [-8, 8], both tails, log and not. (6) An internal entry (a test hook, as the callback test hooks are) and a tinytest
  comparing it with `stats::pnorm` on about 2,000 points, relative 1e-13.
- **Tier:** engine (it changes the routine every latent draw calls). **Draws:** none on the reference host (proof
  above; the grid pins it bitwise). Elsewhere a compiler that fuses a product and an add where R's own build did not
  could differ from R's pnorm in a last bit; the 1e-13 gate allows that, and the package's pnorm is then the one every
  caller gets. **RNG class:** neutral.
- **Gates:** the neutral battery; `make r-math-symbols standalone-math` in tests/cpp; the grid bitwise on the
  reference host, run there by the builder and the reviewer (CI's tests/cpp runs it at relative 1e-13).
- **Bench:** `logistic`, `ordinal`, `nbinom` and `multinomial` at 5,000 rows, 75 trees; target 0.91 to 0.96 for
  ordinal (the loop audit's 4 to 9 percent) and, once L1 is in, level for the other three, whose draws then seldom
  call pnorm. Rows of large shape take the accept-or-keep step, which evaluates no pnorm, so the binomial and negative
  binomial cells use small counts.
- **Mutants:** a scaling product changed (`0.0625` to `0.125` with `* 8.0`: the two splits give the same value in
  exact arithmetic, so only the bitwise grid on the reference host kills it, never the 1e-13 gate); `swap_tail`
  dropped; `ext_pnorm` under R routed back to `Rf_pnorm5` (the symbol check must fail); prefix.h's `pnorm5` mapping
  removed with the old copy restored (the standalone one-pnorm check must fail).
- **Board:** closes engine-own-pnorm (31.5). **Hours:** 4 to 8.

### S2. One row test, one partition loop

- **States once:** which rows a rule sends right, for any storage and kind of rule; and the loop that moves them.
  `withRowTest(data, rule, use)` is the one place a column's storage and a rule's kind are looked up, built on
  [`withColumnCodes`](../../src/bartcore/scan.hpp), which moves into a new header, src/bartcore/rowtest.hpp, beside
  the test objects (`AboveCut`, `AboveCutMissingLeft`, `InCategories`, `InPooledCategories`, each over `DenseCodes`
  or `RankedCodes`). The objects are listed in one `std::tuple` type that `withRowTest` dispatches over and the
  permutation test iterates, so a new one cannot escape the test. `partitionRows(rows, n, goesRight)` is the one loop:
  blocks of 32 or 64 rows whose misplaced rows are noted without a branch, then the two-pointer tail; a test type over
  `RankedCodes` takes the tail alone (C5).
- **Removes:** retired: [`partitionByPredicate`](../../src/bartcore/tree.hpp),
  retired: [`partitionIndicesScalar`](../../src/bartcore/tree.hpp) with its `CodeStorage`, `PartitionRule` and
  `MissingAwareSplit`, and the nine-arm body of retired: [`Tree::partitionChildren`](../../src/bartcore/tree.hpp) (tree.hpp
  about -143 +28); partition.c, partition_body.c, partition_sse2.c, partition_sse4_1.c, partition_avx2.c,
  partition_neon.c and partition.h (599 lines of C); the partition half of simd.c's table and its five build rules (S2
  owns these; S8 takes the flags they leave unused). benchmarks/kernels/grow_from_root.cpp, which calls
  `misc_partitionIndices`, moves to `partitionRows`, and bench.c loses its partition cells. The prediction loops of
  `partitionFlatIndicesOver` go in S4.
- **Docs that name what goes:** block-fusion.md,
  sparse-columns.md, engine-constants.md, gpu-bart.md and mia-missingness.md name the kernels.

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
  the tuple against the naive two-pointer loop, n from 0 to 400, every split share, under ASan+UBSan, and, on the
  commit before the C files are deleted, against `misc_partitionIndicesSparse` as well (C5), its result kept in the
  slice log; the `test-engine-constants.R` pin on the root's two orders still holding; test-simd.R narrowed to the
  vector adds, with the count floors CI holds it to (check-standard.yaml, exact-gates.yaml, sanitizers.yaml) and
  their comments checked against what is left.
- **Bench:** `numeric`, `missing5`, `factor10`, `factor80` and `sparse5`; 200, 5,000 and
  100,000 rows; 75 trees. Targets: missing and factors (x86 / arm64 lens figures 0.57-0.69 / 0.61-0.76 and
  0.49-0.54 / 0.49-0.59). Numeric must not lose at 200 rows by more than 2 percent; block width is the one of 32 and
  64 that passes on both machines, 64 where both do. If neither passes on x86, C4's fallback applies.
- **Mutants:** the pairing changed (the k-th left miss swapped with the (k+1)-th right); the missing-left offset
  dropped; a mask bit shifted (`code + 1`); the tail loop skipped; the identity rewrite extended to columns with
  missing values (the trio's `missing` scenario must fail).
- **Stacks on:** S0 (tree.hpp's leaf sums). **Board:** closes missing-fast-partition (43.4), whose rng note becomes
  neutral (C12). **Hours:** 10 to 16 (the width timed on both machines, the 200-row risk).

### S8. src/misc without per-instruction-set kernels

On main 2026-12-26 (pull request 206, at 7a39da2ce), with S11b; the calls are dec-A713. The arm64 add file stays.

- **Removes:** the moments code with no caller in the package and moments_sse2.c (W13; about 1,620 lines, the
  861 of moments_sse2.c and all of moments.c but the two sums of squares the engine calls (C22);
  the rest has no caller but benchmarks/kernels/bench.c); the per-ISA flag only the deleted files needed (SSE4.1; AVX2's
  stays, for S7e) from configure.ac's checks, src/misc/Makefile, src/Makevars.in, src/Makevars.win and src/misc/config.h.win;
  linearAlgebra_sse2.c (90 lines, C7); the line for SSE4.1 in what `buildInfo()` reports as compiled.isa;
  and the type of a predictor code on the C side, `misc_xint_t`, whose last user went with S2: `XINT_TYPE` in
  configure.ac, src/config.hpp.in, src/misc/config.h.in and .win and standalone/config, the three types.h files whole,
  what copies, cleans or compares them (configure.win, src/Makevars.in and .win, tests/cpp's Makefile and
  standalone-misc.mk, tools/check-win-drift.R, tools/check-build-freshness.R), and benchmarks/kernels/sparse.c takes
  `uint16_t`. simd.c keeps the add table, AVX and the plain loop, and NEON if its timing
  keeps it (C7). benchmarks/kernels drops its moments cells, and docs/design/kernel-vocabulary.md is rewritten to
  what is left.
- **Tier:** engine (build flags). **Draws:** none. **RNG class:** neutral.
- **Gates:** the neutral battery; `autoreconf -i` if configure.ac changes, then a `--preclean` install; win-drift;
  CI check-standard on its six configurations, since the build flags change; if the NEON file goes,
  check-standard.yaml's arm64 step that asserts a SIMD level and test-simd.R's floors are revised with it.
- **Bench:** benchmarks/kernels' add cells, NEON against the plain loop on arm64 (C7).
- **Mutants:** none beyond the battery; the review reads the build files on both platforms.
- **Stacks on:** S0, S2. **Hours:** 5 to 10 (configure, Windows, six CI configurations, the floors).

### S3. The leaf-covariate count fixed at compile time

On main 2026-12-24 (e15b977f7, pull request 170); the builder's calls are dec-A672.

- **States once:** the number of covariates, as a template parameter `q` of one body for q from 1 to 4, a general
  body above; the cached and uncached forms become one body with a `bool` parameter. `BARTCORE_UNROLL` (gcc
  `#pragma GCC unroll`, clang `loop unroll(full)`, nothing elsewhere) sits beside `BARTCORE_ALWAYS_INLINE`.
- **Removes:** the two hand loops of [`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp)
  (about +45 -40).
- **First, one timing** (its answer below). The linear plan's register accumulators (linear-leaf-square-root-factor.md, slice S2, filed as
  linear-leaf-sums-accumulator) go into these same loops, in a slice of their own, if they pay (C16). Before S3 is built, the two prototypes
  that exist, the machine lens's template (scratch/abstraction-audit/machine/plin) and the linear plan's copyfast
  (benchmarks/kernels/linear_leaf_factor.cpp), are timed in the same cells on both machines. S3's implementer runs it and
  records the figures and the answer here: that slice is built, or its item closes. S3's bodies are written so that the
  accumulators go inside them and the loop is never written twice.

```cpp
// today: q read at every row                    // after
for (j = 0; j < numCovariates_; ++j) ...           withCount(numCovariates_, [&]<std::size_t q> {
                                                     cached ? sumRowsOf<q, false>(...) : sumRowsOf<q, true>(...); });
```

- **What the timing said (2026-12-23): the accumulators lose on x86, so they are not built and the item closes.** Time over
  the template's, medians of 7 rounds of one leaf's sums, 1 to 32,768 rows, three memory layouts (x86 an i3-14100 with
  gcc 13, pinned; arm64 a loaded laptop with clang):

  | covariates | x86, crossproduct summed | x86, crossproduct cached | arm64, summed | arm64, cached |
  |---|---|---|---|---|
  | 1 | 0.78-3.01 | 0.88-0.94 | 1.00-1.08 | 1.00-1.02 |
  | 2 | 1.23-2.60 | 1.49-2.47 | 0.98-1.08 | 1.00-1.02 |
  | 3 | 1.05-2.85 | 4.3-10.4 | 0.96-1.04 | 1.00-1.04 |
  | 4 | 1.10-2.85 | 1.48-2.29 | 0.93-1.16 | 1.01-1.06 |

  By sweeps, 75 trees, 200, 5,000 and 100,000 rows: x86 1.08, 1.27, 1.07 for `linear1` and 2.07, 2.83, 1.81 for
  `linear3`; arm64 1.00, 1.00, 0.98 and 0.99, 0.99, 0.95, of which only `linear3` at 200 rows is clear of noise (0.983
  to 0.996). Two things make the difference. gcc keeps the accumulators' loops unless told to unroll them; given S3's
  unroll and otherwise the same, packed sums took the template's time (0.90 to 1.13, but 0.73 to 0.82 at one covariate
  and 8 rows or fewer). On arm64 the gain is the fused multiply-add that its pragma asks for, and that is what moves the
  draws.
- **What S3 gained**, over the engine before it at the same three row counts: x86 0.69, 0.50, 0.76 (`linear1`) and 0.55,
  0.41, 0.62 (`linear3`), draws the same; arm64, by cycles, 0.48, 0.34, 0.38 and 0.36, 0.24, 0.29. Without the forced
  unroll gcc's build takes 1.10, 1.31, 1.09 and 1.95, 2.58, 1.82 times as long.
- **Tier:** engine. **Draws:** none, while no product and add that stand in two statements today share an expression
  after (a compiler may fuse them there). **RNG class:** neutral.
- **Gates:** the neutral battery; hashes equal main for 1 to 4 covariates and for 6 (the general body) on arm64, x86's
  read, not gated (Constraints); a tests/cpp test of the general body against the fixed ones on the same rows.
- **Bench:** the prototype timing above, then `linear1` and `linear3`, 200, 5,000 and 100,000 rows; gcc x86
  with and without the unroll. Targets: x86 0.40-0.70, arm64 0.24-0.47.
- **Mutants:** the dispatch off by one (q + 1 sent to the body for q); the symmetric fill of the crossproduct dropped;
  the projection not zeroed on the cached path.
- **Stacks on:** S0 (the macro's home). **Board:** decides linear-leaf-sums-accumulator (58): C16.
  **Hours:** 4 to 6 with the prototype timing.

### S9. The loop audit's small neutral fixes

On main 2026-12-24 (d145134d0, 77cbe0e84, adb8f4364, d1704233c, c989afd68 and 4dff2d2f8, pull request 170); the
builder's calls are dec-A672.

- **The change.** Arm 4: whether any column can run out of cuts is decided once a sweep and at data setters, and when
  none can, [`hasAnyAvailableVariable`](../../src/bartcore/tree.hpp) answers at once; the tree prior's growth
  probability and its logs come from a table by depth, rebuilt when base or power is set
  ([`CGMTreePrior`](../../src/bartcore/model.hpp)); small fills are plain loops. The node-list step is left out
  (measured -1 to 0). Arm 6: main forms the multinomial probabilities once every sweep, for
  [`checkSweep`](../../src/bartcore/chain.hpp)'s non-finite stop. `checkSweep` is told whether the sweep keeps a draw,
  and where it does not and the category totals are finite, the probabilities are finite too and are not formed. With
  a category offset, which finite totals do not cover, they still are
  ([`MultinomialForestCombiner`](../../src/bartcore/combiner.hpp)). The stop fires on the same sweep as today.
  `WarmRows` (one hint a cache line) is timed with and without on x86 at 75 and 200 trees; it becomes an architecture
  switch only if x86 loses with it. A portable bit count in [`SparseColumnData`](../../src/bartcore/data.hpp) (C5) is
  timed on sparse cells and kept if x86 gains and arm64 does not lose.
- **As built.** Time over the engine before each fix, on x86 (an i3-14100), 75 trees unless named; on arm64
  `numeric` at 200 rows takes 0.94 of the cycles with the first and 0.95 with the second.

  | fix | cells | time | answer |
  |---|---|---|---|
  | the columns that can split | `numeric`, `numeric100`, `factor10`, 200 rows | 0.93, 0.81, 0.90 | kept |
  | the table by depth | `numeric`, `numeric100`, 200 rows | 0.95, 0.95 | kept |
  | small fills as loops | `numeric`, `probit`, 200 rows | 1.02, 1.01 | dropped |
  | arm 6 | `multinomial`, 200 and 5,000 rows | 0.97, 0.95 | kept |
  | no hint | `numeric`, 100,000 rows, 75 and 200 trees | 0.95, 0.96 | off on x86 alone |
  | the bit count | `sparse5`, 5,000 and 100,000 rows | 0.98, 0.98 | kept where there is no count instruction |

  - The columns that can split at a root are listed once a sweep for each forest and dropped when its moves end
    ([`OpenColumnsScope`](../../src/bartcore/model.hpp)), so data setters have nothing to reset. It is a list and not a
    yes or no, so columns of few cuts and factors gain too, and counting or drawing a column asks only a node's
    ancestors. An interaction constraint, trees with different columns, and DART's draw of a column take the walk.
  - The table names the base and power it was formed under and is formed again under any others.
  - A grow sweep keeps no draw, so its check leaves the probabilities unformed too.
- **Tier:** engine. **Draws:** none (the table holds the same values the calls return). **RNG class:** neutral.
- **Gates:** the neutral battery; multinomial-equivalence `--bitwise` covers arm 6.
- **Bench:** `numeric` and `numeric100` at 200 rows (target: x86 0.81-0.84, arm64 0.85-0.90); `multinomial` at 200
  and 5,000 rows; `numeric` at 100,000 rows, 75 and 200 trees, for the hint; `sparse5` at 5,000 and 100,000 rows.
- **Mutants:** the availability flag not reset by `setPredictor` with a factor; the prior table not rebuilt on
  `setModel` with a new power; probabilities skipped on a kept sweep; probabilities skipped under a category offset
  that makes a fit non-finite (the stop must still fire).
- **Stacks on:** S0, S2 (sparse reads). **Hours:** 6 to 10 (four fixes, the prefetch and bit-count timings).

### S4. One replay: for each leaf, these rows

- **States once:** "for each leaf of each tree of a forest, the rows that reach it", over kept or live trees, with
  the leaf values added or multiplied in. `forEachTree(source, forest, ...)` with `KeptTrees{slot}` or `LiveTrees{}`;
  a tree takes a block of rows to its leaves (`routeRows`, 4-byte row numbers) and hands each leaf to the combiner as
  (leaf, rows, count) (C20): `Add{out}` and `Multiply{out}` for constant and variance leaves, and for linear and gp
  leaves the leaf's own per-row fit: over live trees `fitForTestObservation` and `fitForTestObservationForNode`, over
  flattened ones the sums inside `addFlatLinearPredictionsBelow` and `addFlatFunctionPredictionsBelow`.
- **All seven live sites take it:** the sweep's three, by leaf kind
  ([`sampleParametersAndSetFits`](../../src/bartcore/chain.hpp)); the prior draw's three
  ([`drawNodeParametersFromPrior`](../../src/bartcore/chain.hpp)), which add straight into the forest's test total; and
  the variance forest's ([`refreshVarianceTestFits`](../../src/bartcore/chain.hpp)). A gp leaf's is called in its own
  tree's step (C29).
- **The row tests it routes by.** Live trees over the store's codes use S2's tests, made by
  [`Tree::withRowTest`](../../src/bartcore/tree.hpp) after two changes S2 left for here:
  - It reads the training codes only, through [`withColumnCodes`](../../src/bartcore/rowtest.hpp). Both take the
    [`CodeBlock`](../../src/bartcore/data.hpp) to read, `data.train` or `data.test`, so test rows need no second lookup.
  - It leaves out the missing direction where [`hasMissing`](../../src/bartcore/data.hpp) is 0, a flag only
    training values raise, and [`AboveCut`](../../src/bartcore/rowtest.hpp) sends a missing row right. A test row can be
    missing there: an xbart fold whose training rows hold no missing value and whose held-out rows do. Today
    [`Rule::sendsRight`](../../src/bartcore/tree.hpp) reads the rule's direction, left where none was drawn. So the test
    is chosen by the rule's direction alone, for every block; no training row changes sides, and `numeric` is timed
    again, its rules without a direction taking [`AboveCutMissingLeft`](../../src/bartcore/rowtest.hpp).
- **Kept trees have a second lookup.** They are lists of [`FlatNode`](../../src/bartcore/tree.hpp), with no tree, no
  rule and their own [`FlatKind`](../../src/bartcore/tree.hpp), over raw cells and not codes, so `withRowTest` cannot
  serve them: a function beside [`RowTests`](../../src/bartcore/rowtest.hpp), `withFlatRowTest`, picks theirs, and the
  check that a test is listed there moves out of the tree's member to serve both. Flattened trees over new data get
  their own tuple members, `FlatAboveCut<DoubleCells>`, `FlatAboveCut<CodeCells>` and `FlatInMask` over each (today's
  [`DoubleCells`](../../src/bartcore/rowtest.hpp) and [`CodeCells`](../../src/bartcore/rowtest.hpp), the double cut value and
  `codeThresholdBelow` as now), with today's rules: a missing cell is tested before the cut and sent by the node's flag,
  and a pooled mask clamps a code past its words. They join S2's `std::tuple`, so the permutation test covers them;
  predict's own `column.codes() != nullptr` choice moves into `withFlatRowTest`.
- **Threads.** Routing stays threaded as today (each worker's range of test rows, or of new rows above the predict
  cutoff, routed in blocks), so results stay byte-identical at any thread count. dec-B765 (board item
  one-thread-mechanism) moves this site to a persistent C++ pool in S13, whose timing is taken with S4's cheaper
  rows; S4 adds no thread mechanism of its own.
- **Removes:** chain.hpp's eight replay loops, the row-at-a-time walk of test rows in
  retired: [`routeTestRows`](../../src/bartcore/chain.hpp)'s per-tree step, the three loops of
  `partitionFlatIndicesOver`, and the variance loops' zero-fill, add, multiply;
  Sampler's six predict entries become two (about 330 lines out, 130 in, design lens). The live-tree
  `predictVariance`, today reached only from tests/cpp, becomes `forEachTree(LiveTrees{}, ...)` reached from
  `predictVarianceColumns`, and the bridge's `hasVarianceForest && capacity > 0` becomes `hasVarianceForest`: gap 4.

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
  several forests, multinomial, variance, constant, linear and gp leaves, double and code columns with missing values;
  test fits bitwise for `test =`, and after `sampleNodeParametersFromPrior`; xbart's losses bitwise with one missing
  value in a numeric column, so that a fold's training rows hold none; both bitwise at 1, 2 and 4 threads above each
  cutoff; the permutation test over the flat tests. A new tinytest: a sampler with a variance forest and no kept trees
  returns means and variances in the shape a sampler with kept trees returns (dec-B985). Test-row counts not a multiple
  of the block (1,001).
- **Bench:** `test` and `testFactor10` at 1,000 and 100,000 rows (target x86 0.31-0.37, arm64 0.26-0.33); `predict`
  and `predictFactor10` at 100,000 rows (target 0.34-0.54 / 0.28-0.45); `forests` at 5,000 rows and `gp1` at 200,
  which must not lose.
- **Mutants:** the variance combiner adding instead of multiplying; the live source reading saved slot 0; the last
  partial block skipped; the mean forest's scale and shift applied twice; a missing cell sent right where its node
  sends it left (flat double cells); a linear leaf given its leaf value instead of its per-row fit; a gp leaf's test
  fits formed after the next tree's draw; the prior draw's test fits left at zero; a worker's range one row short.
- **Stacks on:** S2, on its branch. SC3's facets hold `predictVariance` and `predictPerForest`, which S4 merges:
  whichever lands second converts them (C33). **Board:** closes variance-predict-live-trees (43.5); touches
  one-thread-mechanism's site. **Hours:** 14 to 20 (the flat tests, function leaves and threads).
- **As built (dec-A663).** Where the text above and this differ, this holds.
  - Live trees: [`Tree::routeRows`](../../src/bartcore/tree.hpp) over a `CodeBlock`, called by
    retired: [`addTreeTestFits`](../../src/bartcore/chain.hpp) for the mean forests and by `refreshVarianceTestFits`. Each
    tree adds into the forest's test total, so `currTestFits` is gone here and not in S4b.
  - Kept and live trees over new rows: [`forEachTree`](../../src/bartcore/chain.hpp) hands over a
    [`FlatTree`](../../src/bartcore/tree.hpp), live trees flattened as before, and `replayConstantLeaves`,
    `replayLinearLeaves` or `replayFunctionLeaves` routes it; `getTrees(newdata)` counts its rows by the same routing.
  - Three kinds of cell, not two: a CSC-backed column's doubles are looked up once a node, as its codes are. Two
    tests of a set of categories, not one, as the live trees have two.
  - Sampler has one [`predictColumns`](../../src/bartcore/sampler.hpp) over what is asked, for `predict` and the two
    facets, which stay as what says that a sampler has forest fits or variances.
  - A prior draw forms no test fits: the next sweep that reports them forms them again, and no call reads them in
    between. So that gate and its mutant are void, and the sweep is the one caller of `addTreeTestFits`.
  - A training split at a column complete in training takes the shorter cut test. The test rows always take the one
    that places a missing row.
  - Timed on x86, 01aef3019 over 823805e2b, 75 trees (ratio, lower and upper end): `test` 0.388 (0.378-0.397) at 1,000
    rows, above its target, and 0.319 (0.308-0.324) at 100,000; `testFactor10` 0.336 (0.327-0.348) and 0.290
    (0.285-0.291); `predict` 0.462 (0.452-0.467) and `predictFactor10` 0.342 (0.334-0.348) at 100,000. `numeric` at
    200, 5,000 and 100,000: 0.994 (0.989-1.003), 0.969 (0.956-0.980), 0.992 (0.989-1.007); `forests` 0.992
    (0.990-1.004), 0.973 (0.879-1.010), 0.994 (0.991-1.002). `gp1` at 200: 0.996 (0.991-1.031) over ten rounds, so
    the upper end is past 1.02. arm64 is owed.
    They are taken in S7c's sitting on the idle laptop, after bench-cells' arm64 control; the x86 `gp1` cell is settled
    by then.

### S4b. The test-row leaf map (D2), and the off-sweep sites

A landing of its own (E2) on S4, and before S7b and S7f. On main 2026-12-23 (6e49abf5b, f5c5e661b, 71eded0d3,
4686023b1, 6fb41dc60, b428ae424 and b5f4ff312, pull request 168); the builder's calls are dec-A670.

- **States once:** where each test row is in each tree, per chain, beside the training rows' map: `testLeafOf`,
  4-byte leaf numbers laid out as `leafOf` is (tree t's block at `t * nTest`), with one stale mark a tree (C23,
  C24). Every tree a chain holds has one: each forest's of several (S5 then forms each forest's test fits from it),
  each multinomial category's, the variance forest's. And a tree's fit at a set of rows through a map, chosen once
  for training and test rows: S0's `treeFitByRow` and a test-row twin, giving a `GatheredFit` over the map for
  constant leaves, `fitForTestObservation` at the mapped leaf for linear ones and `fitForTestObservationForNode` for gp
  ones, no routing. A variance tree's test factor is gathered from the same leaf values
  S4's replay reads, and from S7f's table once that lands (C19).
- **Test fits from it.** A sweep that records test fits rebuilds the marked trees' maps and gathers every tree's fit
  into the forest's test total in tree order, so each test row takes today's
  additions (products, for the variance forest) in today's order and the fits are bitwise today's. The gather runs
  once, after the forest's last tree and before anything that moves leaf values between forests (the multinomial
  centering leaves the test totals alone, and must still); a gp leaf's runs in each tree's own step (C29). The prior
  draw forms no test fits.
- **Rebuilt through S4.** A marked tree's map is rebuilt by S4's `routeRows` with a combiner, `RecordLeaf{map}`,
  that writes the leaf of each row it is handed; S4b writes no routing loop. Threaded as S4 routes (each worker's
  range of test rows, then the gather by the same ranges), so maps and fits are byte-identical at any thread count.
- **The off-sweep sites (C25).** [`addTreeFitsToTotal`](../../src/bartcore/chain.hpp),
  [`subtractTreeFitsFromTotal`](../../src/bartcore/chain.hpp) and [`forestTreeFits`](../../src/bartcore/chain.hpp)
  take `treeFitByRow` and a consumer (an add, a subtract, a store);
  [`rebuildForestTotalFits`](../../src/bartcore/chain.hpp)'s four trees a pass take four `treeFitByRow` values, so
  it serves every leaf kind and [`rebuildTotalFitsFromTrees`](../../src/bartcore/chain.hpp) loses its dense branch;
  the prior draw's two dense adds become `addTreeFitsToTotal`. Each row takes the same operations in the same order,
  so no value moves, and with it no latent mark (Constraints).
- **The help (dec-B994).** In the Memory section of man/dbarts-package.Rd the test-set sentence gives the map's rate:
  "A test set costs its own store, 2 bytes per test cell, plus 4 bytes per test row per tree per chain, since each
  chain keeps each test row's leaf in each tree, and 8 bytes per test row per chain." (S4 made its 16 an 8.) The opening sentence counts the test rows' map beside the two training arrays.
  The same paragraph prices `yhat.test`, which it omits today: 8 bytes per test row per draw per chain, with the lever
  that drops it, `keepFits = FALSE`. docs/design/memory-footprint.md's rows for the test arrays follow.
- **The hazard projection.** [`hazardFitBytes`](../../R/dbarts.R) counts the map: a held-out row takes 4 bytes
  more a tree a chain, and its comment says so. It is the package's one memory projection.
- **Removes:** routing every test row through every tree at every recorded sweep (only marked trees route); the
  hand-made choices off the sweep (S4 took the per-tree test buffer). About 150 engine lines in and 60 out (this plan's
  estimate).
- **Tier:** engine, with the help text. **Draws:** none; the map is scratch, derived from the trees and the test rows,
  never saved, so the state format does not change; test fits bitwise. **RNG class:** neutral. **Memory:** 4 bytes a
  test row a tree a chain, every forest's trees counted (80 MB a chain at 100,000 test rows and 200 trees, beside 800
  MB a chain of kept test fits at 1,000 draws).
- **Gates:** the neutral battery. Draws and test fits bitwise against main on the reference build, with recorded
  sweeps after each of: `setTestPredictor` with every column, with one column, to fewer and to more rows, to none
  and back; `setTestPredictorAndOffset`; `setTestOffset`; `setData` with new test rows; `setCutPoints`; an accepted
  and a refused `setPredictor`; `setState` from a state stored mid-run (restore) and a warm start; with burn-in and
  `n.thin = 5`; one forest, several (re-run in F once S5 lands), multinomial, a variance forest; constant, linear
  and gp leaves; 1, 2 and 4 threads above the thread cutoff; test-row counts not a multiple of the block. A
  tests/cpp debug-build check, beside [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp), that at the
  end of each recorded sweep every unmarked tree's map equals a fresh routing, run over the same setter sequences.
  tests/cpp pins that the off-sweep sites give main's bytes for constant, linear and gp leaves. test-hazard-memory.R
  with the new term. rc-codoc and an Rd check on the help; its figures against the measured peak below.
- **Bench**, against S4's commit: `test` and `testFactor10` at 1,000 and 100,000 rows (target
  at 100,000: x86 0.54, arm64 0.62, the prototype's 13.9 and 15.9 against 25.8 ms, one round; at 1,000 none
  stated); named cells, which must not lose: `testThin10`, the default cells without test rows (a mark a
  taken step), and `setPredictorLinear1` (its dense sites leave the vector add,
  which C7 found faster than a portable loop at 1,000 elements; a loss goes to the reviewer). Peak memory at
  100,000 test rows, 200 trees and 4 chains read against the expected 320 MB more.
- **Mutants:** no mark on a taken birth; no mark on a change move; `setState` marking nothing; `setTestPredictor`
  for one column marking nothing; `setCutPoints` marking nothing; the map kept at the old size after
  `setTestPredictor` with fewer rows; the rebuild skipping the last partial block; a worker's range one row short;
  the gather reading the training map at test rows; a linear leaf's test fit taken as its leaf value; the off-sweep
  subtract written as an add; a gp leaf's test fits gathered after the forest's last tree.
- **Stacks on:** S4 (its routing and combiners). **Board:** closes test-row-leaf-map. **Hours:** 10 to 13 (storage and
  the rebuild 1.5 to 2; the marks at every site 2 to 3; fits for every leaf and forest kind 1.5 to 2; threads 1; tests 2
  to 3; bench and the hazard projection 1; the help 1), 1 to 2 for the off-sweep sites (C26), and 1 for
  `CovariateLeafModel` (C35).

### S13. One way to run threads, then the cutoffs

A landing of its own (E3) on S4: dec-B765's option (a), then dec-A624's first call. Run, grow-from-root and predict
already shared one worker loop, [`runWorkers`](../../src/bartcore/sampler.hpp); the C thread manager that split test
rows and the cutoffs remained. On main 2027-01-01 (030185e1c to 77e84f5f3); the calls are dec-A800. Where the list below
and the next paragraphs differ, the paragraphs hold.

Step 1: [`WorkerPool`](../../src/bartcore/workers.hpp) in the C manager's place, owned by the
chain and kept across runs. A forked child has it and none of its threads: with the C manager it hung at its next run,
and it now lets the pool go and makes its own ([`KeptWorkerPool`](../../src/bartcore/workers.hpp)). The configure probes
stay: the generator's seed reads the clocks, and std::thread needs the pthread flags. A thread the system refuses costs
no error, only time.
Step 2: [`threadsFor`](../../src/bartcore/workers.hpp) gives the test rows and a prediction one rule
in the two cutoffs' place, and neither is a `dbartsControl` setting any more (dec-B1150;
[Work for each thread](../design/engine-constants.md#work-for-each-thread)). The C header's sampler description loses
its two fields, so its hash moves and stan4bart and treatSens are rebuilt.

Timed on the i3-14100, 20 rounds, shipped builds, 4 threads, 75 trees and 1,000 training rows. The pool takes .14 to .54
of the C manager's time at 2,000 to 1,000,000 test rows, .16 in a loop of `run(0, 1)` at 65,536, and .96 (.91 to 1.01)
in one at 1,716, where there is one helper. The rule's figures are in
[Work for each thread](../design/engine-constants.md#work-for-each-thread): the share stays 65,536. Two cells miss their
bars and are accepted: 100 test rows, 1.015 with an interval up to 1.026 where 1.02 was asked, and a prediction at 1,000
rows, .85 where .65 was asked.

The threads that whole chains run on, kept between runs too, were left out at that landing. They were to go in if 4
chains on 4 threads took under .80 of the time of starting them at each run, and took 1.01 in a loop of `run(0, 1)` at
100 rows, 1.98 at 1,000 and 6.2 at 10,000. The cause: the calling thread only waited, and still held its core as it woke
4 others, so two of them shared one, and the processor then ran at about a quarter of its clock. Now the calling thread
runs a share of the chains, or of a prediction, beside one thread fewer, and the same loop takes .19 at 100 rows, .29 at
1,000 and .92 at 10,000, a prediction .53 at 1,000 rows and .67 at 1 row and 400 draws. A thread the system refuses
costs these no error either.

- **States once:** how a set of workers runs and how the first error returns: `runOnWorkers(n, body)`, at the three sites
  that start threads (run, grow-from-root, predict); and a persistent C++ pool the chain owns, for the routing of test
  rows each sweep. An allocation failure in a predict worker then arrives as one, where today it turns generic.
- **Timed first, as ruled:** the pool against the C manager, alternated on one machine, the bench machine, at and around
  the routing cutoff, with S4's routing. If the pool is slower there, option (b) is built: the C manager stays, its
  inverted cleanup flags are mended (6 lines) and the three C++ sites share the helper (about 60 lines).
- **Removes:** the C thread manager in src/misc and its configure probes (about 570 lines out, 120 in).
- **Then the cutoffs (C37),** once S4b is in: benchmarks/R/constant-testfit-parallel-cutoff.R and
  constant-predict-parallel-cutoff.R re-measure the test rows' (65,536 today) and the prediction's (50,000) on both
  machines, and the measured values become the defaults in every place one is written. No NEWS line: 0.9-34's
  `dbartsControl` has neither argument. Dec-B1150 took both cutoffs out instead.
- **Tier:** engine. **Draws:** none; results are byte-identical at any thread count. **RNG class:** neutral.
- **Gates:** the neutral battery; `autoreconf -i` with the probes gone, then a `--preclean` install, and the package
  check on Linux and Windows; test and predict fits bitwise at 1, 2 and 4 threads on both sides of each cutoff; an error
  and an allocation failure planted in the second of four workers at each site return as themselves, with every worker
  joined.
- **Mutants:** the last error kept in place of the first; a worker left unjoined after an error; the pool handed a new
  range before the last one is done; a cutoff changed in one of its places only.
- **Stacks on:** S4; S4b for the cutoffs. **Board:** closes one-thread-mechanism. **Hours:** 6 for the threads, with
  their timing, and 2 to 3 for the cutoffs.

### S5. Several forests' test rows

On main 2026-12-29, as slices 1 to 3 of [several-forests-rows.md](several-forests-rows.md), which has the shape as built
and its calls. The leaf map made at the first sweep that records a test fit (Also here, below) is not built.

- **The change, engine:** the multipliers' basis is carried at the test rows (set with the test predictors, read from
  the test data as `predict(fit, newdata)` reads it); the combiner blends each forest's raw test fits, which each
  forest's test map gives (S4b), as it blends the training fits, and keeps each forest's test fits per kept draw
  beside the combined ones. retired: [`testFitsAreDefined`](../../src/bartcore/chain.hpp), and the refusals of `test =` go
  (R/spec.R, and the bridge's, in sampler_build.cpp); the sampler's `$predict` returns
  the combined fits where it now refuses.
- **The change, R surface (D1, dec-B988):**
  - the fit carries each forest's fits at the test rows as `forestFits.test`, in the shape `forestFits` has at the
    training rows, and `extract(type = "forest", sample = "test")` returns them; its refusal in `extractForest`
    (R/generics.R) goes, and `contribution = TRUE` at the test rows uses the test bases, which the fit keeps;
  - `keepForestFits = TRUE` joins `dbartsControl` and `bart` beside the other switches (the class prototype in
    R/A_class.R, the bridge's control struct, the sampler's run output), and drops each forest's fits at training
    and test rows alike;
  - `keepTrainingFits = FALSE` drops everything kept per training row, each forest's fits included (main keeps
    them); `keepFits = FALSE` still drops every per-row result; the run's memory estimate (R/dbarts.R, beside
    `keepTrainingFits`) counts each forest's channels under the switches;
  - help: man/dbartsControl.Rd and man/bart.Rd describe `keepForestFits` and the new reach of `keepTrainingFits`,
    with the memory cost (each forest's test fits take the forests' count times the combined test fit's memory;
    1,000 draws, 10,000 test rows and 2 forests: 160 MB beside 80 MB); the `extract` and `predict` pages say what
    the test fits hold; feature-matrix.md turns the cell around;
  - NEWS: a line in the 1.0-0 entry, where `forest()` terms are new, that they take `test =`, and one for
    `keepForestFits`;
  - the Memory section S4b wrote gains each forest's test fits and their lever, `keepForestFits = FALSE`.
- **Tier:** engine, with an R-surface part. **Draws:** none; training draws bitwise. **RNG class:** neutral.
- **Gates:** the neutral battery; test fits, combined and per forest, equal `predict(fit, newdata)` and
  `predict(fit, newdata, type = "forest")` on the same draws, with and without a basis, several forests and a
  shared-sd group; training draws bitwise against main; every combination of `keepFits`, `keepTrainingFits` and
  `keepForestFits` (eight) with and without test rows, one forest and several, each checked for which elements are
  present and their shapes, through `bart`, `dbarts` and `dbartsControl`; `extract(type = "forest")` on both
  samples, with `contribution = TRUE`; composition-matrix.R with the cell turned around; rc-codoc for the new slot.
- **Mutants:** the training basis used at the test rows; every forest blended with forest 0's fits; the forests'
  test channels stored in swapped order; `keepForestFits = FALSE` dropping the training channel only;
  `keepTrainingFits = FALSE` leaving `forestFits` in place.
- **Also here:** the test-row leaf map is made at the first sweep that records a test fit, so a sampler that never
  records one holds none (at 1,000,000 test rows, 200 trees and 4 chains it is 3.2 GB); and a tests/cpp check that
  the training totals keep their scale after a prior draw (`resetPriorForestTotals`), which no test sees today.
- **Stacks on:** S4, S4b, G1 (sampler_build.cpp). **Board:** closes several-forests-test-rows (43.8), reshaped onto S4
  (C10). **Hours:** 10 to 14 (the switch and its combinations included).

### S1b. Per-column n.cuts with several forests

- **The change:** the refusal in sampler_build.cpp
  ([`refuseForestComposition`](../../src/sampler_build.cpp)) and its R twin (R/spec.R) go, with
  the comments that say the amplitude chain keeps a uniform cap only. The store already takes per-column caps for
  every model: each constructor that builds one passes it [`maxNumCutsPerVariable`](../../src/bartcore/sampler.hpp).
  Tests: `setCutPoints` and the state round trip under uneven caps; the refusal pin in test-bcf-creation.R is turned
  around; the Rd text.
- **Tier:** R surface. **Draws:** none. **Gates:** the touched test files, lint, air, doc-freshness, codoc.
- **Stacks on:** G1. **Board:** closes multiforest-per-column-ncuts (43.7). **Hours:** 3 to 4.

### S6. One store build, one leaf chooser

- **States once:** building the store, in one private Sampler function the three constructors that build one call, each
  reading [`creationPredictorSource`](../../src/bartcore/data.hpp); and the choice of leaf and stored type, in one
  function taking a generic lambda that makes the sampler, used by [`createSampler`](../../src/bartcore/factory.hpp)
  and [`createSamplerOverStore`](../../src/bartcore/factory.hpp); and which compositions are refused, in one function
  all four factories call, in place of the lists [`createAmplitudeSampler`](../../src/bartcore/factory.hpp) and
  [`createMultinomialSampler`](../../src/bartcore/factory.hpp) keep. Those two do not go through the leaf chooser
  (C21).
- **Monotone on the fold path.** No R door reaches a fold with a monotone constraint:
  [`createSamplerOverStore`](../../src/bartcore/factory.hpp) is reached only from `bartcore_createFromHandle`, which
  only xbart calls (through `bartcoreSamplerFromHandle`), and xbart builds its model without the monotone attribute
  (R/xbart.R) and has no `monotone` argument. So S6 builds no monotone arm for the store path: the chooser it shares
  refuses a monotone constraint there, as `createSamplerOverStore` does today, and a tests/cpp case pins the
  refusal. A monotone xbart would be a new capability ([Engine work not in this
  plan](#engine-work-not-in-this-plan)). Built since (dec-A692): `xbart` takes `monotone`, the store path takes the
  constraint, and the tests/cpp case pins that its draws are those of a sampler handed the predictors.
- **The creation mask (C34).** The shared part of the constructors installs the mask the options give
  (`SamplerOptions::activeRows`), which today they read for the response's scale and the leaf's numbers only; the
  bridge's installation after creation goes, with R's `reapplyActiveRows` on the creation path.
- **Removes:** retired: [`denseCreationPredictorSource`](../../src/bartcore/data.hpp), two of the three store builds and their
  copied chain set-up (each keeps `keepWeights`, the owned copy of the case weights), the second leaf choice (about
  250 lines, machine lens); the refusals of sparse predictors with several forests and multinomial in
  sampler_build.cpp and R, each lifted with a test.

```cpp
// today                                                   // after
Sampler(...several forests...) : data_(build(denseCreation-   std::unique_ptr<SamplerBase> createSampler(store, model, options,
  PredictorSource(x)...)) { ...chains, kept trees again... }    rngs) { return withLeaf(model, options,
createSamplerOverStore: if (monotone) ... else double only      [&]<class L, class Held>() { return make<L, Held>(...); }); }
```

- **As built.** On main (pull request 176); the builder's calls are dec-A680.
  - [`buildStore`](../../src/bartcore/sampler.hpp) builds every store and
    [`initializeChains`](../../src/bartcore/sampler.hpp) ends every constructor: it makes the chains, installs the mask
    and sets up kept trees. [`compositionIsRefused`](../../src/bartcore/factory.hpp) is the one list of refusals and
    [`withLeaf`](../../src/bartcore/factory.hpp) the one choice of leaf. Leaf covariates and single precision with
    several forests or multinomial, which the engine dropped without a word, are refused there; the bridge and R
    refused them already.
  - The mask is installed by the engine at a sampler's creation alone. A sampler made again from its data (a state, a
    copy, a reload) still has it installed after: building it under the mask would put it on another scale before its
    own is restored, and the move between the two would round where main does not. A mask with a value other than 0 and
    1 makes no sampler.
  - Two refusals the plan does not name went too: a factor of more than 100 levels under `factors = "indicators"`,
    held sparse without the caller asking, stopped a fit of several forests or multinomial; and a multinomial formula
    refused a data frame's sparse columns
    ([`liftSparseFormulaColumns`](../../R/mixedMatrix.R) serves it and `dbartsData`).
  - A caller's `na.action` is given a sparse predictor with every value written out, and what it returns is fitted
    ([`sparseAgain`](../../R/mixedMatrix.R)).
  - `$getTrees()` of saved trees counts the training rows where the predictors are sparse.
  - Tests pin the engine's refusals of single precision under a probit response and with Student-t errors, and of a
    kind of response that several forests do not take, and that a sampler made under a mask of all ones holds none.
  - What still refuses: test rows with several forests (S5), a hurdle fit, a list or an environment holding a sparse
    column under a formula, and a monotone constraint over a store; `$setData` did until setdata-sparse-predictors.
- **Tier:** engine. **Draws:** none. **RNG class:** neutral.
- **Gates:** the neutral battery; tests/cpp's factory call sites (about 60, in test_model, test_state, test_monotone,
  test_moves, test_capi); sparse predictors with several forests and with multinomial through state, setters and
  predict; `xbart(storage = "single")` honored (the store path takes the single arm through the shared chooser; the
  refusal goes for gaussian fits with constant leaves and stays, in the shared words, elsewhere; man/xbart.Rd's
  `storage` item says so), with its tests: in tests/cpp a single-storage sampler over a store draws bit for bit what
  one that builds the same store draws; for each constructor, several forests and multinomial among them, a sampler
  created with a mask draws what main's does (installing a mask takes no random number); composition-matrix.R with the
  lifted cells turned around in feature-matrix.md.
- **Mutants:** the mask installed for one chain only; the multinomial constructor reverting to the dense view; the
  store path accepting a monotone constraint (the pin must fail); the single arm dropped; the multinomial factory
  skipping the shared refusal for a variance forest.
- **Stacks on:** G1 (the refusals' file), SC1 and SC2 (the factories read the record and build `Sampler` itself: the
  lambda returns that, and the shared refusal function reads the row). **Board:** closes sparse-every-forest-model
  (43.6) and xbart-storage-single (43.9). **Hours:** 16 to 27 (about 60 call sites, refusals lifted with state, setter
  and predict tests, the four factories, and 1 to 2 for the mask).

### S7. The draw-moving landings

For dec-B1030, which takes all five steps of speed-peer-analysis's trial builds: a move scored where the rows lie, a
row's leaf in one byte, no stored lists of rows, single precision throughout for `storage = "single"`, and eight rows at
a time. bartz's way of scoring is not in it (board item bartz-scoring). Eight landings, I1 to I8 of [Order](#order),
each of which leaves main working. S7a to S7e are the trial's steps 1 to 5; S7f is the variance forest, S7g step 5 on
arm64 and S7h single precision for more models.

**The trials** (throwaway builds, 2026-12-24, against main at 324dfc7c4; i3-14100, plain gaussian fits, 10 predictors,
75 trees, share of main's sweep, most to about 0.03; each row holds those above it):

| | 5,000 rows, 1 chain | 100,000, 1 chain | 1,000,000, 4 chains | sampler's memory at 1,000,000 rows, 4 chains, 200 trees |
|---|---|---|---|---|
| 1 | 0.82 | 0.85 | 0.90 | 6.4 GB, as main |
| 2 | 0.80 | 0.79 | 0.77 | 4.1 |
| 3 | 0.82 | 0.77 | 0.69 | 1.0 |
| 4, single | 0.84 | 0.77 | 0.45 | 1.0 |
| 5, double | 0.67 | 0.64 | 0.55 | 1.0 |
| 5, single | 0.39 | 0.41 | 0.31 | 1.0 |

Main's sweep takes 0.45, 9.4 and 329 ms; today's `storage = "single"` takes 1.16, 1.10 and 0.72 of it. With 200 trees at
1,000,000 rows and 4 chains step 3 takes 0.65, and step 5 0.50 in double and 0.26 in single (2 or 3 rounds). With AVX2
switched off, step 5 in single takes 0.75, 0.84 and 0.36. Step 2 gave step 1's draws to the bit; steps 1, 3 and 5 in
double gave main's trees on 16 short fits, with fits equal to about 13 digits; single gave main's posterior on two
designs, 200 chains each. The steps added about 170, 180, 420, 140 and 1,050 lines.

They did not time 200 or 1,000 rows, weights, factors, sparse columns, test rows or arm64; left out `setPredictor`,
`setData` and `setState`; and kept linear, gp and monotone leaves on their lists. The code (branch speed-proto,
57f6d34ed) is a guide, not merged. "The probes" below are standalone loops on random ids (i3-14100, idle), not sweeps.

**On a Mac the trial's double loses at one chain** (an idle M1 Max, share of main's sweep, 6 rounds, to about 0.02):

| | 5,000 rows, 1 chain | 100,000, 1 chain | 1,000,000, 1 chain | 1,000,000, 4 chains |
|---|---|---|---|---|
| 1 | 0.93 | 0.93 | 0.93 | 0.89 |
| 2 | 0.96 | 0.97 | 0.96 | 0.75 |
| 3 | 1.05 | 1.05 | 1.03 | 0.88 |
| 4, single | 1.08 | 1.02 | 0.98 | 0.54 |
| 5, double | 0.98 | 1.00 | 1.01 | 0.82 |
| 5, single | 0.66 | 0.80 | 0.79 | 0.41 |

- *Step 2* loses to step 1 in the pass, 63 percent of a sweep. The compiler loads 4-byte ids two at a time and bytes one
  at a time, one more load a row, and loads seem to limit that pass. S7b reads eight ids as one word.
- *Step 3* loses again, in the scan: `listRows` is 9 percent of its sweep at 100,000 rows, about the whole loss; relabeling
  does not show in the profile. With 4 chains the loss is 16 percent, not 8 or 9: each chain writes a list of up to 4
  MB, into a cache the chains share. S7c scores in blocks of rows.
- *The trial summed in fours.* Eight sums, S7a's order, take 0.53 to 0.65 of a score there and the scan with them no
  more than today's score at 5,000 rows.
- By arithmetic from these figures and the probes, not timed, a double sweep at one chain on the M1 Max takes about 0.8
  of main's after S7b and 0.9 after S7c. C52 is the check.

#### One order for every sum

What makes the neutral landings neutral (C40). Today a leaf's sum is taken in one of three orders: four banks by row
number in the pass, fives by list position in `sumRows`, and list order in the histograms, and the list's own order
hangs on the moves that made it. The trial's step 5 adds a fourth where it runs, so there the draws hang on the
processor and on tuned limits. In place of all of them:

> Row i of the data goes to sum number i mod W of its leaf, and at the end the W are added in turn, in double. In single
> precision (S7d) that is done for each block of 1,024 rows, and the blocks' totals are added in double.

- So taken, a sum does not depend on how the rows were found, on how many leaves the tree has, or on which instructions
  the processor offers (standalone programs: equal to the bit in every case). The map's width, the end of the lists, the
  vector loops and their limits then move no draw, and each is judged by equality to the bit.
- **No blocks in double.** They bound the rounding of single sums; in double they buy nothing and cost the plain loop 5
  to 8 percent of a pass at 3 to 6 leaves, 23 percent and more from 50.
- **W in double is 4 on x86, as on any other processor but arm64, and 8 on arm64; in single it is 8 everywhere; the
  reference build has 8 throughout** (dec-B1035). In the loops alone eight cost x86 1.075 of four, and four cost an idle
  M1 Max 1.148 of eight. So a seed gives other last digits on x86 than on arm64, and the same draws across machines are
  not promised (docs/architecture.md). S7a's first commit times whole fits on x86 with four and with eight, and eight is
  taken there too if it costs under 2 percent.

  | the plain loop's pass on x86, ns a row (probes) | 5,000 rows, 3 leaves | 5,000, 6 | 5,000, 50 | 100,000, 6 | 100,000, 50 |
  |---|---|---|---|---|---|
  | four sums, map of 4 bytes (today) | 0.50 | 0.48 | 0.49 | 0.56 | 0.59 |
  | four, map of 1 byte | 0.48 | 0.47 | 0.46 | 0.48 | 0.47 |
  | eight, map of 1 byte | 0.52 | 0.52 | 0.57 | 0.54 | 0.54 |
  | eight in blocks of 1,024 | 0.55 | 0.56 | 0.70 | 0.57 | 0.72 |

- **A weighted product is added as it is formed,** in the one loop. The compiler may fuse the two where the processor
  can. Shipped x86 builds have no fused instruction, so they agree at every level; a build that fuses across statements
  (gcc on arm64, `-march=native`) owes the statistical match alone, and test-simd.R keeps its early exit there. The
  reference build keeps `-ffp-contract=on` (dec-B786).
- What is not a leaf's sum (a linear leaf's cross-products, a gp leaf's matrices, a histogram's bins) keeps its own
  order, over rows that are ascending.

#### S7a. The order, scoring in place, the small fixes

On main 2026-12-26 (pull request 194, at 09f01d660), with the normal draws of cheaper-normal-draws, before the one
re-record; the calls are dec-A698 and dec-A699.

Three commits, each reviewable alone; one re-record at the end.

1. **The order.** `LeafBanks`, `sumRows` and `AddToLeaf` follow the rule, the count a constant by stored type and
   processor. tests/cpp holds the sums to the rule written out, at four and at eight, on every machine. `partitionRows`
   keeps rows ascending on both sides, through a buffer the chain lends (about 12 lines for 87, as fast in the trial's
   probe). Every list is then ascending, after a setter and a restore too, so `rootSplitsInRowOrder` and the root's
   special case go. Sparse and dense storage of a column give the same draws, so the help for `sparseDensityThreshold`
   ("not bitwise") and the tolerance in test-engine-constants.R go. Three scans that score a proposal read a merged
   node's rows as its left child's and then its right's: `rule_gibbs`'s, and a death's for a linear leaf and for the
   variance forest. They move a score by a last digit and no sum that is kept. `LeafRuns` goes: with eight sums it costs arm64 1.09
   of the pass without it.
2. **Scoring where the rows lie.** A birth, and a change above two leaves, take the two children's sums and counts from
   the row test over the node's list without moving a row; rows move when the move is kept. All rules, storages, weights
   and families, and monotone leaves. A swap and a change higher up still reorder. Equal to commit 1 to the bit.
3. **The small fixes,** those of dec-A682 and C11, and one for `setPredictor`:
   - the weight total read from the node when the weights are the data's own (arm 3). The first sweep of each `run()`
     sums the weights, and so does every sweep of a run that has a sweep hook, since an R function called there may use
     any setter (`bartcore_runWithCallback`). The other sweeps read them. So whatever changes the weights or the leaves
     (weights, masked rows, predictors, cuts, data, state, a warm start, a prior draw) is covered with no mark to
     forget. test-sweep-order.R, whose hook calls `setActiveRows` today, gains `setWeights` and `setPredictor`. An
     accepted death sums its leaf anew. Not where weights change each sweep
     ([`workingWeightsVaryPerSweep`](../../src/bartcore/chain.hpp), multinomial, a mean forest beside a variance forest,
     several forests with multipliers). The builder checks that nothing else can change them inside a run;
   - the prior draw rebuilds the map; retired: [`leafOfStale`](../../src/bartcore/chain.hpp) goes. The builder checks the
     rescaling moves, which then run on sweep 1 with every leaf at zero;
   - a rescaling step scales the cached total in place; retired: [`totalFitsScaleBound`](../../src/bartcore/chain.hpp) goes;
   - retired: [`drawByMatheronsRule`](../../src/bartcore/model.hpp) keeps the gathered loop alone;
   - [`formReportedFits`](../../src/bartcore/chain.hpp) adds the offset in its one pass;
   - the two sums of squares join the total-fit pass if that gains (C22);
   - the regression behind the starting sd takes the design in blocks of rows and keeps one triangular factor (QR), so
     it holds no copy of the design (left to S7 by dec-A684, pull request 182). It moves the sd's last digits, and so
     every gaussian draw. Not the normal equations, which square the condition number and could misjudge the rank;
   - **`setPredictor` leaves alone the trees it cannot change.** Today
     [`collectSurvivors`](../../src/bartcore/chain.hpp) keeps every tree of the first forest, whatever column moved, and
     takes each one's fit out of the total and puts it back, which rounds. It is to keep the trees that split on a
     column that moved, as for later forests; with linear leaves every tree, where that column is one of the leaf's
     covariates. The call gets faster in the usual case, and S7c can be neutral.

- **What dec-A682's seven items become:** the count of sums by platform (1) stands, within the one order; row order at
  the root (2) and four lanes in `sumRows` (4) fall under the one order; the map after a prior draw (3), the rescaled
  total (5), the gp loop (6) and the offset (7) are in commit 3.
- **Re-record:** all three baselines and the snapshots; the pins in stan4bart and bartCause in the same step (three of
  four values in each). Before it, the same trees, with fits equal to about 1e-10, on short fits of every scenario, bcf
  and multinomial among them (as the trial's check.R). If cheaper-normal-draws pays, its commit comes after this check,
  which it would break, and before the recording; S7a then owes the comparison of many chains that M owed.
- **Bench:** `numeric`, `missing5`, `factor10`, `sparse5`, `weighted`, `probit`, `linear1`, `setPredictor` (new),
  `setPredictorRefused` (new) and `deep` (new: 5 trees under a prior that favors depth) at 200 to 100,000 rows.
  `numeric` at 5,000 and 100,000 under 0.98; every other cell under 1.02. Commit 1 is timed alone too, with four sums
  and with eight on x86, so the price of the order is on record.
- **Built, it misses that bar in `sparse5` and `deep`.** On x86 (i3-14100, one chain), time over that of main at
  d2566e212, three small changes after M's build, with the 95 percent interval over 5 or 10 rounds. The ratio is of each
  side's fastest round, so it can lie outside its interval:

  | cell | rows | S7a alone | as landed, with the new normal draws |
  |---|---|---|---|
  | `sparse5` | 200 | 1.086 (1.061, 1.091) | 1.050 (1.010, 1.038) |
  | | 1,000 | 1.073 (1.056, 1.079) | 1.023 (1.035, 1.057) |
  | | 5,000 | 1.015 (1.015, 1.032) | 0.996 (0.997, 1.022) |
  | | 100,000 | 0.971 (0.968, 0.994) | 0.945 (0.935, 0.988) |
  | `deep` | 200 | 0.982 (0.977, 1.003) | 0.843 (0.839, 0.937) |
  | | 1,000 | 1.005 (1.006, 1.022) | 0.959 (0.911, 1.006) |
  | | 5,000 | 1.047 (1.040, 1.049) | 1.020 (0.974, 1.025) |
  | | 100,000 | 1.029 (1.030, 1.047) | 1.025 (1.007, 1.036) |

  Where that number and the ratio of the medians say different things, as landed:

  | cell | rows | fastest rounds | medians | interval |
  |---|---|---|---|---|
  | `sparse5` | 200 | 1.050 | 1.022 | 1.010, 1.038 |
  | | 1,000 | 1.023 | 1.049 | 1.035, 1.057 |
  | `deep` | 5,000 | 1.020 | 0.997 | 0.974, 1.025 |

  So as landed `sparse5` loses 2 to 5 percent at 200 and 1,000 rows and `deep` 2 to 3 at 100,000; `deep` at 5,000 shows
  no loss. S7c is judged on the interval's upper end, as every cell is.

  `numeric` at 100,000 rows takes 0.969 (0.947, 0.982), its interval's end past 0.98. Every other cell is under its bar.
  The stored lists' end should bring `deep` back; of `sparse5`'s loss about 2 points are a second reading of the column
  and most of the rest the one order, which S7c does not remove (an estimate). S7c's bench holds both to the build
  before S7.
- **A refused one-column `$setPredictor`** takes 0.139 ms (1,000 rows, 75 trees; bench-sampler.R on the laptop) and took
  about 0.09 after 28b3ac2a; the cause is not traced, since S7a and S7c rewrite the path. Both time it beside the
  accepted call.
- **Hours:** 22 to 31 (the order 4 to 6, scoring 5 to 7, the fixes 7 to 10, 2 to 3 of them the regression, the re-record
  with the shifted seeds, the exact gates and the two consumers 6 to 8).
- **As built.** On main (pull request 194, at 09f01d660).
  - What landed: the one order, moves scored before any row moves, and the small fixes (dec-A698); the normal draws
    (dec-A699); all three baselines and the snapshots recorded again; the free-coefficient BCF gate (mode 2b of
    benchmarks/R/bcf-exact.R), rebuilt.
  - The last review's fix: a sampler given a stored state now drops the sums a linear leaf kept of its own past, which
    on a build that fuses multiplications with additions could change the last digits of what it drew next. It moves no
    draw of a reference build, so nothing was recorded again.
  - Gates: on the reference build, the three compares to the bit and the snapshot files, after the last fix too; the
    exact gates, quick (the one that failed, bcf-exact.R, passes as rebuilt); 60 chains a side against main for bcf and
    multinomial; the same trees as main once main's normal draws and its skip of the rescaling steps after a prior draw
    are put back. Against the old baselines by z-score, 60 of 61 scenarios pass (MANIFEST's row gives the miss). After
    the last fix, on x86, the R suite (57,172 results, none failing) and tests/cpp. The nightly checks on the branch
    (run 51923944437) passed.
  - Owed: S7c's bar, which holds `sparse5` and `deep` to under 1.02 of the build before S7; S7a's Mac timings on an
    idle laptop, not yet taken; the normal draws' Mac run is taken (under 1.01 in all 9 cells). The
    re-recorded pins of stan4bart and bartCause are on their mains (stan4bart pull request 42, bartCause 50).

#### S7b. The map in one byte

On main 2026-12-26 (pull request 199, at 8aa2f5665); the calls are dec-A706.

- **States once:** a type, `LeafMap`, holds which leaf a row is in, for training rows and test rows alike, and from S7f
  for the variance forest. It starts at one byte, the node's index in its tree. When a tree of the forest passes 256
  nodes the whole map becomes four bytes a row, once, and stays so. No refusal, and no limit a user sees. The byte is a
  type of its own (`enum class : uint8_t`): a plain byte may alias anything, which costs the row loops.
- **When it widens:** before a move that could pass the limit, where the chain takes the room a move may need
  ([`reserveForMove`](../../src/bartcore/chain.hpp)), so a failed allocation leaves the state as it was. Every route
  that installs trees asks the same function first: setters, `setState`, warm starts, grow-from-root.
- **Eight ids are read as one 8-byte word** (C51), once a batch, and handed to the fits and the sums alike; the low byte
  is the first row's, so a big-endian machine reads them one by one. In cycles on the M1 Max, same bits: 0.81 to 0.84 of
  the pass that loads each byte, 0.89 to 0.91 of the one over 4-byte ids, 0.87 to 0.89 of today's; weighted 0.83 to 0.85
  and 0.81 to 0.92 of the first two. It is plain C++. On x86 it is timed too, and taken there if no slower.
- Two bytes were declined in docs/design/memory-footprint.md ("do not reopen"); dec-B1030 reopens it for one byte. That
  row and [`TestLeafMap`](../../src/bartcore/test_leaf_map.hpp) change with it.
- **Draws:** none. **Gates:** the bitwise battery; a tests/cpp fit whose limit is lowered to 8 nodes, equal to the same
  fit at one byte and at four; one real tree past 256 nodes; an allocation refused at the widening.
- **Bench:** `numeric` at 100,000 rows, and at 1,000,000 with 4 chains, under 0.98; every other cell under 1.02. **On
  arm64,** before it merges, the pass is counted in cycles, which a laptop in use allows: no more than over S7a's map,
  weighted and not.
- **Hours:** 5 to 8.
- **As built (dec-A706).** Where the text above and this differ, this holds.
  - A tree drawn from the prior or grown from the root has no known size until it stands, so its map is widened just
    after; a refused allocation there leaves that tree one leaf.
  - The word is read on x86 too, faster than the bytes in 8 of 8 cells.
  - The pass that rolls the residual and sums the leaves has a function for each sum and each width of the map, since
    one function for all of them took rchk past a GitHub runner's memory.
  - No draw moved. The sweep's pass on arm64 takes 0.79 to 0.97 of main's cycles; on x86, 1,000,000 rows on 4 chains
    take 0.833 of main's time.
  - The bench bar is not all met: `numeric` at 100,000 rows ends its interval at 0.984, `linear1` is at 1.023 to 1.063
    at 5,000 and 100,000 rows, and `linear1` at 200 rows, `predict` at 100,000 and `setPredictor` at 5,000 are
    unsettled. `linear1`'s loop is the same machine code at another address.
  - The 30-cell memory grid of docs/design/memory-footprint.md is not recorded again (needs an idle machine).

#### S7c. No stored lists

On main 2026-12-27 (pull request 215, at e62e653e1); the calls are dec-A727, and the landing with its costs dec-B1084.

A tree then holds its nodes and their counts; where a row is, the map alone says. Two routines replace the lists, and
one of them exists:

- **"The rows under this node", ascending, into the chain's one list.** Births, changes, swaps, perturb, `rule_gibbs`,
  grow-from-root, linear and gp leaves run on the lent list as written, S7a's scoring included; a kept move then writes
  its leaves to the map, and a death turns two ids into one.
- **`forEachRowBlock` with [`Tree::routeRows`](../../src/bartcore/tree.hpp) and
  [`RecordLeaf`](../../src/bartcore/rowtest.hpp)** (S4b's, for test rows) sends rows from the root to their leaves, for
  every rule and storage, at the cost of a tree's depth. The setters use it for training rows.

**The scan that finds a node's rows is written 16 rows at a time,** as one small C file in src/misc: SSE2 on x86-64,
NEON on arm64 (with the score, 0.60 of the plain loop's time on the M1 Max, 0.68 at worst), a plain loop elsewhere. Each
is part of its platform's baseline, so it needs no flag and no choice at run time. Measured for this plan on the
i3-14100, the trial's step 3 against its step 2, one build with the trial's intrinsics and one with a plain branch-free
loop (8 rounds, 3 for the last column; 95 percent intervals):

| | 1,000 rows, 1 chain | 5,000, 1 chain | 100,000, 1 chain | 1,000,000, 4 chains |
|---|---|---|---|---|
| 16 rows at a time | 0.99 (0.96, 1.03) | 1.01 (0.96, 1.06) | 1.02 (0.98, 1.05) | 0.91 (0.89, 0.94) |
| plain loop | 1.16 (1.15, 1.17) | 1.20 (1.13, 1.27) | 1.19 (1.18, 1.20) | 0.92 (0.88, 0.96) |

**A leaf is scored in blocks of 2,048 rows,** each block found and then summed, so the list stays in the first cache; a
whole list is written only for a move that reorders one. The sums do not change. On one core of the M1 Max that takes
0.94 to 1.03 of the time of the whole list; with 4 chains at 1,000,000 rows, where it should matter, it is not timed
yet, so the builder times both.

With the plain loop the lists' end would cost a sixth or more of a sweep at 100,000 rows and below until S7e, and for
good on a processor without AVX2.

- **Monotone leaves** go as constant leaves: their draw reads sums and the tree, never a row. **Linear and gp leaves:**
  the map joins their fits; one counting pass over it lists every leaf's rows in order for the draw. A linear leaf's
  cache of cross-products is keyed by a mark on the node, set when a move or a setter touches it, not by a copy of its
  rows. A gp leaf's rows are summed in every tree today, though only a leaf past `gp(max.leaf.size = )` reads the sum:
  they are summed for those leaves alone. **The variance forest** kept its lists until S7f.
- **`setPredictor` and `setCutPoints`, a change that may be refused:**
  1. *check:* the trees that split on a moved column are routed under the new codes, counting alone. An empty leaf, or a
     monotone order broken by a new missing direction, refuses. Nothing was written to a map, so a refusal puts back the
     store and the rules; today every tree is routed back;
  2. *commit:* for each tree S7a keeps, the old fit leaves the total by the old map, the rows are routed again into the
     map, the new fit joins, and a row whose total moved is marked for the latent draw. It cannot fail: its room is
     taken in [`prepareRevalidation`](../../src/bartcore/chain.hpp).
- **One row at a time** (`UpdateSessionImpl`): for mean trees its table of each row's leaf, 4 bytes a row a tree, goes,
  since nothing writes to it once it is built and the map holds the same. For variance trees it stayed until S7f gave
  them a map.
- **A forced change, `setData`, `setState`, warm starts, copies.** All end the same way: route every row from the root
  into the map, take the counts, collapse a node with an empty side through a table from old id to new, weights summed
  by leaf. Leaf values are read before the store moves. Where a forced change also moves the cut points, a merge weighs
  each leaf by the rows it held before (`LiveRows` in `mapOldCutPointsOntoNew`), so those weights are summed by the old
  map first. Room is taken before anything is written. [`settleAfterAllocationFailure`](../../src/bartcore/chain.hpp)
  loses the partition it rewrote the map from: a kept move writes tree and map with nothing allocated between, so a tree
  in a sweep needs no repair, and a tree being installed or routed anew becomes one leaf of value 0 with its map all one
  id. The state's format does not change: it holds trees, not rows.
- **A forced change of some columns, and a new grid for some,** visit every tree today
  (retired: [`refreshEveryTree`](../../src/bartcore/chain.hpp)). They are to take the columns that moved, as the unforced change
  does, and leave the other trees alone; every row is still marked for the latent draw (`markEveryRow`). A tree left
  alone is not taken out of the total and put back, so this moves last digits after such a change.
- **Kept, with the reason:** linear leaves hold a fit for each row, 8 bytes a row a tree. It is a value, not a
  place.
- **Removes:** `indexBuffer`, `Tree::indices`, a node's begin and end, `snapshotSubtree`'s copy of the rows,
  `repartitionSubtree`, `WarmRows`, the row lists in the covariate cache (up to 256 MB).
- **Draws:** none, but for last digits after a forced change of some columns or a new grid for some (above), whose
  scenarios are recorded anew. The lent list ascends where S7a's three scoring scans read left child, then right, so
  there it rests on no uniform draw falling between two scores a last digit apart: with `rule_gibbs` at 0.3, a fit whose
  scan read its rows in order was the same to the bit (stage 1's review of S7a).
  **Gates:** the bitwise battery, setters and restores among its scenarios, and `$setData` with sparse
  predictors if setdata-sparse-predictors is in; the standing check of the map against a walk of the tree, after every
  move, setter and restore in the fuzzer; a refused `setPredictor` leaves map, trees, leaf values and marks as they
  were, to the bit; allocations refused one by one at every setter.
- **Bench:** `numeric` at 1,000,000 rows and 4 chains under 0.98; all others under 1.02, `linear1`, `linear3`, `gp1`,
  `setPredictorLinear1`, `setPredictor`, `setPredictorRefused` and `deep` among them, at 200 to 100,000 rows. On the
  laptop the bar for a refused one-column `$setPredictor` at 1,000 rows and 75 trees is about 0.09 ms (S7a).
- **On x86, `sparse5` and `deep`** at 200, 1,000, 5,000 and 100,000 rows are timed against M's build too, and come under
  1.02 of it in every cell: S7a landed slower there (dec-A698, call 2), and S7c is where that is won back. If a cell
  misses, S7c waits and the maintainer gets the figures, before 1.0-0.
- **On arm64** (C52) `numeric` and `weighted` at 5,000 and 100,000 rows with one chain and at 1,000,000 with 4 are timed
  for M's build, S7a, S7b and S7c, in one sitting on an idle laptop, before S7c merges. S7b under 1.02 of S7a. S7c under
  1.02 of M's build in every cell: a Mac's default fit is then no slower than before S7, on about a sixth of the memory.
  The landing reports the step's own cost, S7c over S7b, beside that comparison. If a cell misses, S7c waits and the
  maintainer gets the figures; if the lists must then stay on Macs, the logical of C52 is designed, its default his. The
  same sitting takes bench-cells' arm64 control and S4's timings.
- **Hours:** 18 to 28 (the scan and the moves 4 to 6, setters and restores 7 to 10, linear and gp leaves 4 to 7, tests
  that read lists, in 14 files of tests/cpp, 3 to 5). Two commits at least: constant and monotone leaves, then linear
  and gp.
- **As built (dec-A727, dec-B1084).** Where the text above and this differ, this holds.
  - No mean forest keeps a list of rows: each finds them in the map. A node carries a mark that names its set of rows,
    and one cache (src/bartcore/leaf_cache.hpp) holds what linear and gp leaves keep. The variance forest kept its
    lists, and one row at a time its table, until S7f. A mean tree takes 1 byte a row, 5 before.
  - A map is filled again after a collapse by routing the tree's rows, with no table of old id to new. A linear or gp
    tree's rows are listed by parting them at each split, not by one counting pass. The check of a change that may be
    refused reads rows until every leaf has one.
  - A forced change of the whole matrix no longer sums a gp forest's total anew.
  - Draws: none moved but the last digits named above. No scenario moved, since every forced change in them was of all
    columns, so two were added (`columnforce`, `linearcolumnforce`; 63 in all), and an exact gate,
    benchmarks/R/latent-column-exact.R.
  - The x86 bar for `sparse5` and `deep` is missed against M's build, measured before the review's small fixes:
    `sparse5` 1.06 at 1,000 rows and 1.03 at 5,000, `deep` 1.09 at 5,000 and 1.06 at 100,000. Linear leaves on x86
    are slower than in the build just before (dec-B1084). The maintainer accepted both and had it merge.
  - arm64 (C52, dec-B1033): on an idle M1 Max `numeric` and `weighted` take 0.59 to 0.91 of M's time, at 5,000 and
    100,000 rows on one chain and 1,000,000 on 4. A Mac's default fit is no slower than before S7, so the lists do not
    stay there and the logical of C52 is not designed.
  - Blocks of 2,048 rows showed no gain over one list on arm64 (2 chains at most); they stay as planned.
  - Linear leaves' sums are taken by leaf in the pass over the rows, as constant leaves' are (dec-A734, at 3208bf395).
  - Owed: S7a's and S7b's timings on the idle laptop; the 30-cell memory grid of docs/design/memory-footprint.md.

#### S7d. Single precision throughout

- **As built.** Where the text below and this differ, this holds
  ([9. The pass in single precision](../design/reduced-precision-storage.md#9-the-pass-in-single-precision)).
  - Blocks are of 2,048 rows. The pass takes rows a block at a time and tells its consumer when one ends
    ([`forEachRow`](../../src/bartcore/rowpass.hpp)): S7e's loop takes a block.
  - The weights are turned to single when they change and not as a block is read, in units of a power of two near the
    largest. No sum reads a mask, so none is kept.
  - A set of leaves is scored less one leaf of its own total, in single alone: sums of the same rows by two routes differ.
  - A tree that a move changed sums its weights again in its next pass; in double the move's own sums stand. S7e ended
    the difference, as it takes a move's sums as the pass does.
  - One chain's single fit takes 0.84 to 0.88 of its parent's time at 5,000 and 100,000 rows, and four chains' 0.96 at
    1,000,000; with weights the last is 1.045, since each chain rounds the weights for itself. S7e has one copy for all
    the chains.
  - Of the five designs, the mean far from 0 tests nothing, the response being centered, and weights from 1e-40 to 1e40
    are a case for tests/cpp. In their place: counts on a few cells, 20,000 rows; and a factor, missing values and a
    jump, 10,000 rows. Beside them, single against double from one seed.
- With `storage = "single"` the leaf values a pass reads, the weights, the products and the eight sums of a block are
  single too, and blocks of 1,024 rows come in, closed over the tree's leaves and not all its nodes: at most 128 single
  adds to a sum. Totals, the score, the leaf draw and sigma stay double.
- **Weights** (the trial had none) are turned to single as a block is read, divided by the largest the forest's sweep
  reads (by 1 if that is 0), and the block's total is multiplied back, so none becomes infinite. Which rows are masked
  is read from the double weights: one too small for single is not taken for a 0.
- **Which fits:** those that take `storage = "single"` today. S7h takes the rest.
- **Help:** the `storage` item says "Leaf draws and sums stay in double precision" and gives speeds; both change. The
  default stays double.
- **Draws:** single fits alone. **Gates:** the bitwise battery on all else; the scenarios `single` and `wtsingle`
  recorded anew; 200 chains against double, by a rule written before the run, on five designs (Friedman's; weights from
  0.1 to 10; weights from 1e-40 to 1e40; Student-t errors; a response with a mean far from 0) for sigma, fits and their
  intervals.
- **Bench:** `single` against S7c's at 100,000 rows and at 1,000,000 with 4 chains under 0.98; at 200 and 5,000 under
  1.02. **Hours:** 5 to 8.

#### S7e. Eight rows at a time, on x86

- **As built.** Where the text below and this differ, this holds
  (docs/design/kernel-vocabulary.md, "A tree's rows, many at a time").
  - Scoring takes a whole branch, rules above a split too, of up to 16 leaves, those it had before being nodes below
    32, and a kept move is written by the same loops. All the map's rows go by, so a node with under 1 in 32 of them is
    left to the plain loops.
  - The single pass takes trees of up to 16 leaves, all nodes below 32. The double pass takes up to 6 leaves with nodes
    below 16: a row's change is read from a table by its two nodes, which beats looking up either leaf's place first.
  - The first tree's pass, factors, sparse columns and the variance forest's roll stay with the plain loops.
  - Last, a move in a single-precision fit sums as the pass does, in single by blocks of 2,048 rows over the rounded
    weights, where it summed in double (docs/design/reduced-precision-storage.md, section 9). It moves single fits in
    their last digits, and no other. The sampler rounds the weights once for all its chains. On the i3-14100 a single
    fit takes 0.82 to 0.85 of its time before at 5,000 and 100,000 rows, and 0.68 to 0.74 of double's.

- **Where the code lives (C43).** In src/misc, one C file for AVX2, behind the table in simd.c that picks the vector
  adds today; no intrinsics in src/bartcore (C14). The choice at run time, the flags in `configure` and src/Makevars.win
  and the checks on six platforms exist there; a C file built with `-mavx2` cannot leak a shared inline function that
  then runs on an older processor, as a C++ header can; test-simd.R already holds every level to the same draws. The
  price is a call a block, and S8 keeps the AVX2 flag.
- **What is written, in this order,** each adopted on its own timing:
  1. *scoring:* a plain cut's two sums and count over the map, by masks, double and single. Most of the trial's gain in
     double came from here. For small nodes the 16-row scan may win (probes: 0.18 against 0.28 ns a row at 6 leaves, a
     tie at 3), so both are timed and the node's share of the rows chooses;
  2. *the single pass:* one loop by number of leaves alone, up to 8, both fits from tables held in registers (ids under
     16). Roll and sum in two loops take 1.14 to 1.33 of it;
  3. *the double pass:* one loop, both fits read from a table in memory, sums by comparison: 0.77, 0.88 and 0.96 of the
     plain loop's pass at 2, 3 and 4 leaves (four sums). The trial's own form, with fits by comparison, loses from 3
     leaves on. Left out if a sweep gains under 2 percent;
  4. *route and relabel:* ids from one cut on 16-bit codes, missing values sent their way, for setters, test rows and
     kept moves, if the `setPredictor` or `test` cell gains 2 percent.
- **The plain loop** serves everything else: more leaves, higher ids, factors, pooled factors and sparse columns in
  scoring, the sweep's first tree, whose residual is formed from the response, and processors without AVX2. It gives the
  same bits, so a limit costs time and moves nothing: one timing on the i3-14100 sets each.
- **By platform:** x86-64 with AVX2 (Linux, Windows, Intel Mac, CRAN's binaries) takes the vector loops, chosen when the
  package loads; x86-64 without takes the plain loops and S7c's scan; arm64 the same until S7g; the reference build the
  plain loops alone (C45).
- **Windows:** GCC there does not align the stack for 32-byte registers (GCC bug 54412), so a vector the compiler spills
  can crash. The file loads and stores unaligned, keeps sums in plain arrays between blocks, and is tested at `-O0` too,
  where everything spills; the reviewer looks for aligned stack moves in the object Rtools makes.
- **Tested against the plain form:** in tests/cpp each loop to the bit, over block lengths 1 to 1,024, every leaf count
  to its limit, ids at 15 and 16, negative zeros, infinities and the smallest numbers; test-simd.R's fits at every
  level, with weights, missing values, factors and single added, on CRAN's and CI's machines; the scenarios of the three
  equivalence scripts on x86, one shipped build at level 0 against itself with AVX2.
- **Bench:** against S7d: `numeric` and `single` under 0.98 at 5,000 and 100,000 rows and at 1,000,000 with 4 chains;
  all other cells, and every cell with AVX2 switched off, under 1.02.
- **Draws:** none. **Hours:** 12 to 18.

#### S7f. The variance forest

On main 2027-01-01 (d77527719 to 60f6d0349); the calls are dec-A799. Its own forest type (dec-B987), on S7b's map, with
no list and no factor a row.

- **As built.** Where the text below and this differ, this holds.
  - The leaf table does not depend on the rows, so `setData` copies nothing: `refreshVarianceForest` works on the table
    itself, and a merge weighs a leaf by the weights of its rows, summed before the store changes.
  - A sweep starts with one pass that writes u e^2 / s^2, u the precision weight or 1; its first tree is then rolled as
    the others are, with 1 for the previous tree's inverse
    ([`SquareRolled`](../../src/bartcore/rowpass.hpp)).
  - The counts are chosen at the start of each sweep, not at the data setters: none where every row counts once, the
    weights where they are frequencies, a 0/1 vector where a precision weight or the mask is 0.
  - [`ConstantVarianceLeaf`](../../src/bartcore/model.hpp) is a `ScalarLeafModel`, and the mean forest's step that sums a
    tree's leaves as its rows roll serves both ([`sumLeavesInPass`](../../src/bartcore/chain.hpp)).
  - s^2 is the product of the leaf values to the bit between sweeps, from creation on, so a copy or a reload has its
    original's. It is not formed again where a setter touched no variance tree.
  - The four scenarios move by about 1e-14, with the same trees on short fits. A variance tree takes 1 byte a row, 12
    before, and a sweep 24 bytes a row of scratch, 40 before.
  - Time, as a share of the time before, with 40 variance trees beside 1, 75 or 200 mean trees: x86, the i3-14100,
    shipped builds, one chain, 5 rounds run twice, which agree within .007 in every cell.

    | | 200 rows | 1,000 | 5,000 | 100,000 |
    |---|---|---|---|---|
    | `variance1` | .49 | .31 | .23 | .18 |
    | `variance75` | .70 | .51 | .44 | .40 |
    | `variance200` | .83 | .68 | .61 | .58 |

    Fits without a variance forest (`numeric`, `weighted`, `linear1`, `test` and `setPredictor`, at 200, 5,000 and
    100,000 rows) take .989 to 1.009 of the time before. Four of these fifteen cells had intervals past the bar of 1.02
    and were run again, 10 rounds: `numeric` at 5,000 rows 1.008 (.988 to 1.023), `weighted` at 5,000 1.017 (.998 to
    1.029), `linear1` at 100,000 .999 (.995 to 1.005) and `test` at 100,000 1.006 (.999 to 1.021). Three ends stay a
    little past it, which is accepted.

- **States once:** a row's place in a variance tree (the map) and how its value rolls: `r[i] * (h_j(i) *
  inverseNewH_{j-1}(i))`, a multiplicative sibling of `ResidualRolled`, the second factor from a table of inverted leaf
  values, so no division a row; restarted from a fresh product at each sweep's first tree (C2). The fresh product at the
  sweep's end stays, so the rolled one's rounding reaches neither a report nor a latent mark.
  [`ConstantVarianceLeaf`](../../src/bartcore/model.hpp) scores from the node's (sum c, sum c r), summed as any leaf's,
  with the count vector c in place of the weights: 0 for a zero weight, 1 for a positive precision weight, w for a
  frequency weight, built once at the data setters.
- **Where the leaf values live (C19).** Each tree gets a table of them, as `muByTree` is; it is state. Today the factors
  a row are their only live store, so each path that reads them is restated:
  - `revalidateVarianceTrees` checks by counting, as S7c, and leaves table and map alone; `rebuildVarianceFactors`
    commits, and marks each row whose product moves; the one-row session reads the map and loses its table;
  - `setData` copies the table before the store resizes; `refreshVarianceForest` merges and collapses on the copy, then
    installs it;
  - `setState` and warm starts (`installVarianceTrees`) take the table from the flattened trees;
    `storeVarianceSavedTrees` and `getState` read it;
  - `startVarianceForestFresh` and `resizeVarianceStorage` size and reset it; `sampleVarianceForestFromPrior` writes it;
    `reanchorVarianceForest` scales it;
  - `settleAfterAllocationFailure` sets the tree it stopped in to one leaf value of 1, re-forms the product and marks
    every row, with no allocation;
  - `liveVarianceTreeVariation` and the variance trees' test map read it.

  A leaf with no row reads 1 when flattened, as today; an assert says no public route reaches one. The builder confirms
  against the [`stateFormatVersion`](../../src/R_interface_bartcore.cpp) registry that the state's format holds.
- **Eight rows at a time:** its scoring takes S7e's loops where its sums are theirs; the multiplying roll stays plain
  C++.
- **Removes:** retired: [`formTreeResidual`](../../src/bartcore/chain.hpp), retired: [`applyLeafFactor`](../../src/bartcore/chain.hpp),
  retired: [`recoverVarianceLeafValues`](../../src/bartcore/chain.hpp), the leaf's own row walk,
  retired: [`ScaleLeafModel`](../../src/bartcore/model.hpp), retired: [`factorByTree`](../../src/bartcore/chain.hpp), and the last use of
  a stored list.
- **Draws:** variance-forest fits alone; the scenarios hetforce, hetswap, hetpartial and hetsetdata recorded anew, all
  others bitwise. **Gates:** heteroscedastic-exact.R, aft-hetero-pit.R, frequency-exact.R; two tests/cpp pins: the node
  pair equals today's `accumulate()` (n, ssr) on the same rows under precision, frequency and zero weights, to rounding,
  and a refused `setPredictor` leaves leaf values and s^2(x) as they were, to the bit; test_marks.cpp's variance cases
  unchanged; a debug check of the rolled product against a fresh one.
- **Bench:** `variance1`, `variance75`, `variance200` at 5,000 and 100,000 rows, under 0.98 (the design study expected
  0.49 to 0.60 on x86 for `variance200`). **Hours:** 22 to 33.

#### S7g. Eight rows at a time, on arm64

In the trial the single loops took 0.61 of step 4's sweep at 5,000 rows on the M1 Max, 0.79 at 100,000, 0.81 at
1,000,000 and 0.76 there with 4 chains: what makes `storage = "single"` faster than double on a Mac below 1,000,000
rows. The double loops took 0.93 to 0.98 of step 3's, over plain code without eight sums or the word load, so what they
add now is not known.

**Both are timed,** in one sitting on the idle laptop: S7e's pass and scoring in NEON, behind the same table, each over
the plain loops of the same build, eight sums and the word load in. Each is adopted alone: under 0.98 at 5,000 or
100,000 rows and over 1.02 nowhere. Where none gains, the table keeps the plain loops there and the result is written
here. No draw moves either way, so no re-record.

In 1.0-0 (dec-B1010): without it most families on a Mac would be offered an option that gains nothing at one chain
(dec-B1032). **Hours:** 5 to 10, 1 to 3 of them the double form.

#### S7h. Single precision for more models

- **As built.** Where the text below and this differ, this holds
  (docs/design/reduced-precision-storage.md, section 10).
  - The order by family fell away: no family needed code of its own. The engine changed in three places, once for all:
    the total of a row far from its fit, the score of a monotone move, and one place that picks the stored type.
  - Multinomial models do not take it.
  - The gates are two sweeps from one state and the totals over a run, which see rounding, and chains against chains,
    which see the wiring, on one hard design a family and judged by relabeling. S7d's rule rests on paired chains, and a
    latent draw takes more or fewer random numbers as the fit moves, so latent families' chains part in a few sweeps.
  - There are five new scenarios, one for each path and not each family: `singleprobit`, `singlenbinom`,
    `singlevariance` and `singlemonotone`, and bcf's `numeric_single`.
  - The library's code grows by 14 percent on x86-64, under the third that was the bar.

Every model with constant leaves, monotone ones included, before 1.0-0 (C50, dec-B1032). Today these fits refuse
`storage = "single"`, in [src/sampler_build.cpp](../../src/sampler_build.cpp) and
[`refuseMultinomialStatement`](../../R/spec.R). What is single is what S7d makes single; latent draws, totals and
everything a user reads stay double.

- **The rule:** a family gets it once it is shown to give double's posterior, whatever it gains. One that does not keeps
  its refusal, and the reason goes into docs/design/feature-matrix.md. Each is timed against double at 100,000 rows and
  75 trees with one chain and at 1,000,000 rows with 4 chains, for the help alone.
- **Order,** a commit each, by what each adds:
  1. *binary (probit), ordinal, survival (aft and hazard), and monotone leaves:* the latent draw changes the response
     alone;
  2. *binary (logistic), count (nbinom), and a mean forest beside a variance forest, itself double* (this one after
     S7f): weights that change each sweep, S7d's scaling redone each time. A hurdle fit is two of the fits above;
  3. *several forests, bcf among them, then multinomial:* one residual a forest, and the two factories
     ([`createAmplitudeSampler`](../../src/bartcore/factory.hpp),
     [`createMultinomialSampler`](../../src/bartcore/factory.hpp)) take a stored type.
- **Out:** linear leaves, whose fits and matrices are double, so little of a sweep would be single; they keep
  their refusal.
- **Draws:** none that runs today; double fits bitwise. **Gates:** for each family, 200 chains against double, on S7d's
  rule and two designs, one of them hard for the family (rare events, separated classes, a category of few rows); one
  new equivalence scenario each; composition-matrix.R with the lifted cells turned around; the size of the installed
  library before and after, since each model is compiled twice.
- **A user sees** fewer refusals and a wider `storage` item in the help, which says where single gains: many rows,
  several chains, and little where a family's latent draws take most of the time. It is written after S7g, so that it
  holds on a Mac. Whether single becomes the default is the maintainer's, after S7h and S7g, with a check on more
  designs, weights and probit.
- **Hours:** 12 to 18 (the stored type through the latent draws and two factories 5 to 7, refusals, help and tests 3 to
  4, the timings and posterior checks 4 to 7).

#### Every feature on the new path

| feature | on it from | how, or why not |
|---|---|---|
| weights | S7a; single S7d; vector S7e | the product added as it is formed |
| masked rows (weight 0) | S7a | a masked row has its place in the map and counts as a row of its leaf, as today; it adds nothing to a sum |
| several forests, bcf, multinomial | S7a to S7c, S7e; single S7h | the same pass for each forest; weights that change each sweep are summed each time |
| logistic, ordinal, nbinom, probit, hurdle, survival | the same | the latent draw writes z and w; the pass reads them |
| factors, subsets, pooled factors, sparse columns | S7a to S7c | the row test on the lent list. No vector scoring: a test by bit set or rank has no gain shown |
| missing values | all; vector S7e | a direction in the test |
| monotone leaves | S7a to S7c, S7e; single S7h | sums alone |
| linear leaves | S7c; no single | rows by a counting pass; sums over covariates keep S3's loop |
| variance forest | S7f | |
| `rule_gibbs`, grow-from-root, perturb, swap, change of an inner node | S7a the sums; S7c | the lent list |
| DART, blocks, interactions | untouched | they choose a variable; no row is read |
| prior draws | S7a, S7c | the tree is drawn, then its rows routed |
| test rows, their map | S7b; vector route S7e | the byte map, the same widening |
| `setPredictor`, one row at a time, `setCutPoints`, `setData` | S7a which trees; S7c how | above |
| `setState`, copies, warm starts, `keepTrees` | S7c | trees are stored, rows routed anew |
| `predict` | not on it | flattened trees over raw doubles; no map outlives the call. S4's blocks stay |
| threads | all | a chain's map and list are its own; no sum depends on a thread |

#### Over all eight

- **The timing rule,** fixed here before any run: x86, the i3-14100, nothing else running, bench-cells.R, 5 rounds, the
  interval's upper end; 200, 1,000, 5,000 and 100,000 rows with one chain and 1,000,000 with 4 chains. The figures in
  each slice are its pass marks; a cell whose interval holds its mark is run again at twice the rounds. arm64 is timed
  where S7c and S7g say. At the end S7e is compared with M's build: at most the trial's share plus 0.08 in the trial's
  own cells, or the difference is explained before S7 closes.
- **Memory:** the sampler's own share at 100,000 rows (200 trees, 1 and 4 chains) and 1,000,000 (75 and 200), measured
  as the trial did, at S7b, S7c and S7f; then the figures in the Memory section of `?dbarts-package`,
  [`hazardFitBytes`](../../R/dbarts.R) and docs/design/memory-footprint.md, in the same landing.
- **Exact gates (quick),** S7a: bd-balance.R (plain, weighted, constmissing, zeroweight), change-balance.R,
  swap-balance.R, categorical-exact.R, mask-redraw-exact.R, frequency-exact.R, negbin-exact.R, logistic-reference.R.
  S7d, S7f and S7h as they say.
- **Before S7a's re-record:** the R suite and tests/cpp's sampler suite at shifted seeds, and each test that passes by
  luck mended (test-warm-start-kinds.R, test-augmentation.R, lines 314 to 393 of test-setstate-force-update.R; twelve
  checks of the sampler suite, a scattered-subset scan check and two Student-t checks). Why test-pdbart-survival.R gave
  no result on an instrumented build is found out here too.
- **Standing checks, in the counters build:** at every proposal the sums taken in place equal, to the bit, those of the
  reordered rows, over the row-test tuple, the nine families and 200 and 5,000 rows; at every sweep's end the map equals
  a walk of each tree.
- **Mutants.** S7a: the right child scored with the left's sums; the lane taken by list position; the missing direction
  ignored in scoring; a merged leaf's weight total not taken anew; a run's first sweep reading old weight totals after
  `setWeights`; a sweep after a hook's `setWeights` or `setActiveRows` reading old totals; arm 3 chosen for logistic,
  Student-t errors, or beside a variance forest; the map left as it was after a prior draw; a linear leaf's covariate
  moved and its trees left out. S7b: no widening at `setState`; at a test map; the limit off by one. S7c: the scan's
  last rows, past a multiple of 16, dropped; a commit that skips a chain; a collapse that maps an id wrongly; a forced
  merge weighed by the new rows; the covariate cache's mark not set by a setter; a row not marked for the latent draw.
  S7d: a block's total held in single; a small weight taken for a mask. S7e: an id of 16 let through; the odd rows at a
  block's end dropped; the missing code sent the wrong way. S7f: the product not restarted; zero-weight rows counted;
  precision-weighted rows counted w times; the old table used for the inverse; the table not copied before `setData`;
  re-anchoring that skips it. S7h: the scale kept from the sweep before.
- **Lines,** estimates: engine and C about 2,840 in and 2,120 out, tests about 1,300 in.
- **Board:** the chain split (dec-B764) builds its shared forest base on the map; rule-gibbs-linear-variance-leaves
  scores a variance leaf from S7f's pair.

### S10. R per-call costs

On main 2026-12-27 (pull request 207, at 9f579f949; dec-A718).

Built with outer-loop-call-overhead (Order 45), over every call of a loop and not only arm 7's three. An interrupt
check asks R only when the last was 50 ms ago or more, inside [`userInterrupted`](../../src/host_r.cpp), and a
faked interrupt of the tests still counts each poll; a method reads the sampler's fields from its environment, once;
[`controlMovesReadByNoForest`](../../R/forestDoor.R) builds a default control only where every forest states a move
setting of its own; a setter's values are checked in one pass in C; a test set or new rows are read against the predictors'
names and level tables, not a copy of their values; and a state's kept draws are written from the store. Gates:
test-monotone.R and test-capi.R (whose first form failed), then the R-surface battery.
[`bench-calls.R`](../../benchmarks/R/bench-calls.R) times the calls beside 0.9-34.

## The checks that catch the next case (S11)

Gate-only slices, reviewed at the R-surface tier.

**S11a, landing B, before every slice it gates: bench-cells.R.**

- benchmarks/R/bench-cells.R: `Rscript bench-cells.R compare <libA> <libB> [cells=...] [rows=...] [trees=...]
  [rounds=...]`. Cells: numeric, missing5 (the direction is drawn with each rule, so a fit takes both), factor10,
  factor80, sparse5, weighted, probit, logistic, ordinal, nbinom, multinomial, variance (1 + 40, 75 + 40, 200 + 40),
  linear1, linear3, test (n.test = n), predict, single; and, timed only when named, testFactor10, predictFactor10,
  testThin10, numeric100, setPredictorLinear1, forests and gp1. Each process runs one library and one cell (warm-up sweeps,
  then timed blocks, the median of the blocks); arms alternate by round; data seeds vary by round and match across
  arms. It prints a verdict against `bar=`, ms a sweep, each cell's ratio to the numeric cell of the same library, the B/A
  ratio of each round and the interval over the paired rounds that the bench rule reads, and a hash of the fitted values. A cell a library
  refuses is reported as refused, not timed. Its positive control is S0: main before it against main after, whose
  weighted gain at 5,000 rows is about a third on x86 and 7 percent on arm64 (S0's plan), and a library against
  itself, where 19 in 20 of the 95 percent intervals should cover 1.

**S11b, landing C2: the source check, the cell test and the refusal reasons.** On main 2026-12-26 with S8 (dec-A713);
the cells' further axes on main 2026-12-27 (pull request 208, at 48dee9d6e; dec-A719).

- tools/check-engine-shapes.R, run by lint.yaml: (1) `is_same_v<ResidT` in src/bartcore only on a line holding
  `static_assert`; (2) `columnIsSparse(` and `sparseColumn(` in src/bartcore only in data.hpp and rowtest.hpp, and
  from S4 on, which extends the rule, no `codes() != nullptr` storage choice outside them (predict's own goes in S4);
  (3) no `#include` of a `.c` file anywhere under src/; (4) written against the tree S8 leaves: no
  `<immintrin.h>`, `<arm_neon.h>`, `<misc/intrinsic.h>`, `_mm` name or NEON vector name (`vld1q_`, `vaddq_`,
  `float64x2`) in src/bartcore; in src/misc, those only in simd.c (its cpuid probe), linearAlgebra_neon.c if C7's
  timing keeps it, and the row loops' own files, the 16-row scan (S7c), one for AVX2 (S7e) and one for NEON (S7g), which join the list by name.
  S8 drops `<misc/intrinsic.h>` from the add files that use nothing from it (linearAlgebra_avx.c is
  a plain unrolled loop). Like tools/check-lint-rule.R, it plants each violation in a temporary copy and fails if any
  planted case passes.
- The pull request's C++ job compares the test programs in tests/cpp with the leak job's lists in
  .github/workflows/cpp-tests.yaml (the comparison alone, about 10 lines): the leak job runs only at night, so a
  suite left off its lists turns the next night red.
- A compile flag, `BARTCORE_PATH_COUNTERS`, set only for a second tests/cpp program that holds the cell test, all of
  its objects built with it (C30), turns `BARTCORE_COUNT_PATH(p)` into an increment of a per-path counter; in every
  other build it is empty. The chain's `fusedSuffstatRuns_`, which the ordinary program's tests read, stays. Paths:
  block partition, plain partition, score in place, score by reordering, combined pass, update then sum by leaf, block
  routing, row-at-a-time routing, block replay, flat replay a row at a time, test map gathered, test map rebuilt.
- tests/cpp/test_cells.cpp, 10 sweeps of 5 trees a cell. The base grid is every cell of (dense, sparse) x
  (cut, missing left, missing right, factor of at most 63 levels, pooled factor) x (weighted, not) x (double, single) x
  (mean forest, with a variance forest) x (no test rows, test rows), 160 cells. A further axis is crossed with the
  row-test axes (storage x rule, 10 cells) by the slice that reaches it (C39): predict (kept trees, live trees) with S4;
  leaf kind (monotone, linear, gp) with S4b; several forests with S5; multinomial and the factories
  (`createSamplerOverStore` beside `createSampler`) with S6; uneven cut counts with S1b. It asserts that no fallback
  path counted except in a listed cell, each listed with its reason as a plain constraint. Cells refused at creation are
  counted as refused and skipped; their words are pinned by composition-matrix.R, not here. The list at landing C2:
  sparse takes the plain partition (blocks measured slower on x86 while the rank read calls a library popcount);
  a swap and a change of an inner node score by reordering, and variance trees in every move (until S7f); the vector
  loops, a path of their own from S7e, are not taken on a processor without them, by a tree past their limits or for a rule
  other than a plain cut; test rows and predict route a row at a time (until S4). From S4b on, a
  cell with test rows also asserts that the test map was gathered and that it was rebuilt for fewer trees than the
  sweeps' trees in all (a rebuild of every tree every sweep is the fallback). S4, S7a, S7c and S7f each shrink the list in their
  own landing; S5 and S6 turn refused cells into running ones. The further axes are on main but for `createSamplerOverStore`,
  whose sweep is the same, and two slow ways they list are board linear-leaf-covariate-loops; [README.md](README.md), under cpp-tests, says what the cells are, which slow ways are left
  and what ends each. S5, S7c, S7f and S7h each change the test and that list. Of dec-B985's eight gaps, the grid with
  its later axes reaches 1 (rule), 3 (model kind with test rows), 4 (predict, live), 5 (model kind with sparse) and 7
  (uneven cuts); 6 (factory with single) is S6's bitwise test, and 2 and 8 are R-side and are composition-matrix.R's
  cells.
- What the counters cannot see: they report an existing fallback being taken. A new copy written apart, with no
  counter, is seen only by the source check's rules and the review questions below; nothing catches it mechanically
  in general.
- Refusal reasons: each refused cell of docs/design/feature-matrix.md carries its reason (a ruling may be cited
  there), and benchmarks/R/composition-matrix.R fails on a refused cell with no reason (C13), its disagreements
  resolved (C31). It runs at landing C2 and at each landing that lifts or adds a refusal (F, H1, H2).

**S11c, landing J, beside S7: the cost table and the review questions.**

- benchmarks/cell-costs.sh runs bench-cells.R's cells under `valgrind --tool=callgrind` (Linux, in the container job)
  with collection on the sweep alone, and writes instructions a row a tree a cell;
  benchmarks/baselines/cell-costs-<sha>.csv holds each cell's ratio to numeric, an expected bound and, above 1.3, the
  reason. The script fails on a cell above its bound or above 1.3 without a reason. It is a weekly alarm in the valgrind
  workflow, not a landing gate: the bench rule gates each landing, and catches the 4 to 30 percent items below 1.3 that
  the table is not meant to. Its bounds are recorded once S7e and S7f are on main, so it sees drift from there, not slowness that
  exists then; the 1.3 rule and its reasons are what face that. bench-cells.R's time ratios cover the memory-bound cells
  callgrind misjudges.
- Three questions join the Reviewer checklist of docs/plans/README.md: "Which cases does this fast path refuse, and
  what was measured for each?"; "For which other type, leaf, storage, weight or kind of tree does this loop exist?
  Name the copy and why it is one, or use it."; "Is any count, width or bank number written by hand where a constant
  exists?"

- **Mutants (all three):** each planted pattern of the source check (a NEON name and `<misc/intrinsic.h>` in
  src/bartcore among them); a fallback forced for missing-left (the cell test must fail); a linear-leaf cell routed
  a row at a time after S4 (it must fail); a new row-test type added to `withRowTest` (it must appear in the
  permutation test's count); a refused cell's reason removed from feature-matrix.md (composition-matrix.R must
  fail); a cell's bound lowered below its measured ratio (cell-costs.sh must fail).
- **Hours:** S11a 5 to 8, S11b 5 to 8 (C39), S11c 4 to 6 (callgrind toggles in a container job, bounds
  with reasons).

The next slice that touches tests/cpp/test_sampler.cpp also mends its two `const FlatNode leaf;` declarations, which
clang 18 refuses.

## The latent draws' slices

Ruled by dec-B1004 (L1 to L6) and dec-B1009 (L7), from the audit of dec-B989; the slices, gates and timings owed are in
scratch/latent-loops-audit/synthesis/slices.md. Hours are to build.

| slice | what | draws | waits for | hours |
|---|---|---|---|---|
| L1 | the Polya-Gamma unit draw's two tests settled cheaply | none | its x86 timing | 2-3 |
| L2 | the unit draw's proposals; the shared exponential | every family that draws an exponential | L1; its proof, refereed | 4-5 |
| L3 | which draw a row takes: the cheaper one; the step's table retimed | rows between the old and new edges | L2; S12 for the table | 3-4 |
| L4 | multinomial on the shared draw; its margins as sums | rows of 8 or more trials there; margins in the last digits | L3; S9's arm 6 | 4 |
| L5 | sums of logs as one product (nbinom's size, logistic's scale move) | rarely | nothing | 3-4 |
| L6 | ordinal: probabilities kept, rows grouped | rarely | S12 and its re-timing | 4-5 |
| L7 | one function per family's draw; then the shared layer | none | landing I | 2 + 5 |

- **L1** is a landing of its own; its brief is scratch/latent-loops-audit/synthesis/build-1.md, its builder's calls
  dec-A660. It makes sweeps faster, so its run becomes the bench-sampler baseline.
- **L2 to L6** landed on their own with the trees' sum every 100 sweeps, as M (C27, dec-A683); the calls are dec-A665.
  Their gates are the shifting battery and ten exact gates more: logistic-reference.R,
  frequency-exact.R, negbin-exact.R, multinomial-exact.R, ordinal-exact.R, fresh-latents-exact.R,
  probit-k-scale-exact.R, t-exact.R, aft-exact.R and hazard-exact.R. They replace the loop audit's A9, which S7 no
  longer has.
- **The maintainer's condition (dec-B1004), "that we have the right distributions":** a written proof of the combined
  draw, checked by an independent referee before L2 is built; an agent other than the builder compares every changed draw
  with a reference made another way (the exact distribution function and an independent sampler), over shapes and
  log-odds on both sides of every switch; the results go to him before landing M. About 4 to 6 hours, in the reviews.
  L2 and L3 were compared as they were built, and the multinomial slice, L5's sums, the step's two floors and a whole
  fit of each kind on L6's build and again on M's. A carried chain at a count of 1e6 is left out, too slow to finish.
- **L6** is built: a whole ordinal sweep takes 0.79 to 0.81 of its time at 5 categories on x86, against the line of 0.95
  set before the timing.
- **Timed on arm64 after M,** on the idle laptop, 2026-12-24 (scratch/latent-landing/arm64/run.sh, its figures under
  out/run-20261224-174908 there); every line set beforehand held, so the edges stay as the x86 timings set them. A
  sweep's time over that of the slice before: L3 0.77 and 0.75 at rare counts of 15 and 20 trials; L4 0.97, 0.88 and
  0.86 at 3, 5 and 10 categories, 0.74 with several trials a row; L5's running product 0.90 nbinom and 0.85 logistic; L6
  0.81 to 0.83 at 5 categories. The step's floor of 700 trials against 1,000: 0.69 to 1.00. L3's rule takes at worst
  1.96 times its fastest draw (the line is 2), at 10,000 trials and log-odds 9. The trees' sum adds 0.2 percent at most.
  Each edge between two draws is a choice of speed only, since every draw is exact or a step that keeps the exact
  distribution, and the choice reads the shape, the log-odds and the mark, never the row's value. So a poor edge costs
  time and biases nothing, but a moved one changes which random numbers a row takes: it would mean another re-record,
  S7a's if it lands with S7a. Not among these edges are the bounds that the exactness proofs or the pinned error bounds
  rest on (`kMeanDrawEdge`, `kLevyEdge`, `kStepLargestShape`), which no timing may move. The sums' interval of 100
  sweeps trades time against rounding, so a timing alone does not lengthen it. No Windows timing: the draw is exact
  there.
- **Recorded with M:** the three baselines, with the first records of k3trials, logistick and binomialonesided, and the
  snapshots. NEWS takes no line for M (dec-A683).
- **x86 timings of S7** are taken on another box than M's (an i3-14100), so each compares its own two builds there.
- **L7** is planned work, not to be cut (dec-B1009). It rewrites `drawAugmentationDistributions` and
  [`responseKindOf`](../../src/R_interface_bartcore.cpp), which SC1 leaves keyed by the kind.

## Engine work not in this plan

Each with who placed it. An agent moves no engine work past 1.0-0 (dec-B1010).

- The chain split and, on it, forest settings shared across forest kinds (W2) and one forest type for both kinds: after
  the release, ruled (dec-B764, dec-B987).
- The `rule_gibbs` move on linear leaves and the variance forest: ruled to be built, with no date (dec-B1001, board item
  rule-gibbs-linear-variance-leaves). It needs S3's and S7f's sums, so it can follow S7f.
- A monotone constraint on xbart's folds: a new capability no R door asks for, left out by an agent (dec-A624); built
  after S7a on its own item (dec-A692).
- The refusals of scratch/path-consistency/inventory.md outside dec-B985's eight: `dart()`, survival times and Student-t
  errors for several forests were shown with the eight as option (c), and the eight alone were ruled. The others that
  list marks as open have no ruling and no date.
- bartz's way of scoring, inside the pass each tree makes anyway: a study of its own, after S7 (dec-B1030, board item
  bartz-scoring).
- The mix of moves, in the mixing study: after the release, ruled (dec-B1003, dec-B1010).

## Verification

Every R call sets `R_LIBS` to the slice's own absolute library; `dbarts:::buildInfo()$mode` is `reference` for the
bitwise gates; every engine commit installs with `--preclean`.

```sh
tools/local-checks.sh $LIB                                # once, on the reported commit: all a neutral slice owes
# the draw compares; GitHub makes its own before the merge. Here while working, and for M's and S7a's recordings
R CMD INSTALL --preclean --configure-args=--enable-reference-build -l $REF .
R_LIBS=$REF Rscript benchmarks/R/equivalence.R compare benchmarks/baselines/equivalence-41890bd7.rds --bitwise --strict-coverage
R_LIBS=$REF Rscript benchmarks/R/bcf-equivalence.R compare benchmarks/baselines/bcf-equivalence-41890bd7.rds --bitwise
R_LIBS=$REF Rscript benchmarks/R/multinomial-equivalence.R compare benchmarks/baselines/multinomial-equivalence-41890bd7.rds --bitwise
```

- Neutral slices: every equivalence scenario reports "identical draws (same RNG stream)", counted against the
  scenario total, no "max |z|" line; exit status read per gate, never through
  a pipe.
- M, and again S7a: after the shifting battery, `Rscript tools/regenerate-snapshots.R`, then `equivalence.R record`, the
  bcf and multinomial records, each new baseline compared without `--bitwise` against its predecessor, the |z| reported.
  equivalence.R's scenarios all pass; the bcf and multinomial fallback, one short chain, fails on a change of seed
  alone, so those two are judged on many chains of each build (24 against 24 for L2, 60 against 60 for M). S7a moves
  rounding alone: it owes the same trees on short fits of every scenario instead, and the many chains too if
  cheaper-normal-draws joins it. S7d and S7f record only the scenarios they move, the rest compared `--bitwise`. Then
  the exact gates listed under the landing in quick mode, and the MANIFEST rows naming those gates as the oracle.
- The three baselines are MANIFEST's current rows, recorded at S7a (61, 19 and 12 scenarios); a slice reads MANIFEST
  again at its start.

## Totals

Agent hours. "To build" is the planned figure, the larger of two independent estimates where there are two (S4b has one,
C26), and is what a slice's own **Hours:** gives. "Expected" is the unit of [Order](#order): review and fix round in, box
waits out. Like slices, from first prompt to last report (scratch/sampler-core-critique/critique.md, section 3), ran two
ways, so there are two factors:

- **Rewrites** that move no draw and need no timing took a quarter to a half of plan with its reviews
  (host-neutral-engine's S2a, 5 hours of 16.5, and S2b, 7.5 of 33.5): 0.3 to 0.5 times build and review.
- **Timed or draw-moving** work took 1.3 to 2.7 times its build hours, reviews in (the single-precision pass, 24 of 9;
  the approximate draws' S2, 64 of 30.5, and S3, 16 of 12): 1.5 times where only timings judge it, 1.8 where draws
  move or, as in S7h, each case owes a check of its posterior.

| slice | landing | kind | to build | review | expected |
|---|---|---|---|---|---|
| S2 | C1 | timed | 10-16 | 3-5 | 15-24 |
| S4 | E1 | timed | 14-20 | 3-5 | 21-30 |
| S7a | I1 | moves draws | 22-31 | 4-6 | 40-56 |
| S7b | I2 | timed | 5-8 | 2-3 | 8-12 |
| S7c | I3 | timed | 18-28 | 5-7 | 27-42 |
| S7d | I4 | moves draws | 5-8 | 2-3 | 9-14 |
| S7e | I5 | timed | 12-18 | 4-5 | 18-27 |
| S7f | I6 | moves draws | 22-33 | 3-5 | 40-59 |
| S7g | I7 | timed | 5-10 | 1-2 | 8-15 |
| S7h | I8 | timed, posterior checked | 12-18 | 3-4 | 22-32 |
| L7 | L7 | rewrite | 7 | 3-4 | 3-6 |
| L1 | L1 | timed | 2-3 | 2-3 | 3-5 |
| S12 | D | rewrite | 4-8 | 1-2 | 2-5 |
| S3 | D | timed | 4-6 | 1-2 | 6-9 |
| S9 | D | timed | 6-10 | 1-2 | 9-15 |
| S8 | C2 | rewrite | 5-10 | 3-5 | 3-8 |
| S11b | C2 | rewrite | 5-8 | 1-2 | 2-5 |
| L2 to L6, the proof and the distribution check | M | moves draws | 22-28 | in M | 40-50 |
| total-fits-rounding-fault | M | rewrite | 2-4 | 2-3 | 2-4 |
| S1b | H1 | rewrite | 3-4 | 1 | 1-3 |
| S6 | H2 | rewrite | 16-27 | 3-5 | 6-16 |
| S4b, with the off-sweep sites and C35 | E2 | timed | 12-16 | 4-6 | 18-24 |
| S13, the threads | E3 | timed | 6 | 2-3 | 9 |
| S13, the cutoffs | E3 | timed | 2-3 | in E3 | 3-5 |
| S5 | F | rewrite | 10-14 | 3-5 | 4-10 |
| S11c | J | rewrite | 4-6 | 1-2 | 2-4 |
| this plan | | | | | 321-489 |
| SC1 to SC3 | K1, K2 | rewrite | 35, reviews in | | 12-18 |
| the bridge half | G1 | rewrite | 6-9, reviews in | | 3-4 |
| the header stage and its ports | G2 | rewrite; ports as planned | 54, reviews in | | 24-33 |
| all | | | | | 360-544 |

The evidence is thin: two slices stand behind the first factor, and a third of that kind, the approximate draws' marks,
took 5.5 hours of 6.5; three stand behind the second, all of which moved draws. The ports (11 of G2's hours) have no
like slice. Not counted: what is on main (S0, S11a, cpp-tests-engine-once), speed-peer-analysis, S10,
cheaper-normal-draws and setdata-sparse-predictors (their own items).
