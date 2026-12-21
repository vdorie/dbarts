# engine-abstractions: each question a row loop asks, answered once

Status: PLANNED 2026-12-20 on main f8b1d46c8, for dec-B987 (with dec-B984, dec-B985 and dec-B986); revised the
same day on main 9ed9687a9 from its blind critique (ready after changes) and dec-B988; amended 2026-12-21 for
dec-B990 (the test-row leaf map, now S4b), dec-B989 (the latent-draw audit) and the single-precision review's F5
(in S4b). Built in the slices below, each with its own board item.

agent: one opus implementer a slice; one opus reviewer a landing who runs the mutants; a sonnet reviewer for the
R-surface and gate-only slices (S1a, S1b, S11).
rng: neutral for every slice but S7. S7 is shifting: every fit's draws move in their last digits, the
posterior does not. Single-precision draws move in S0, under its own plan.
window: before 1.0-0 (dec-B987). Engine landings are serial; S7's draw changes land once, with one re-record.
budget: about 138 to 211 agent hours to build and gate, 31 to 42 more for reviews (the larger of the plan's and
the critique's estimates, slice by slice: [Totals](#totals)); engine and C code about 3,250 lines out and 1,250
in (lens estimates, and this plan's for S4b), about 2,100 of the removal C under src/misc; tests about 1,600 lines
in. The latent-draw audit (dec-B989, under 10 agent hours) is reading, outside these totals.

## Goal

Each question the engine's loops over rows ask has one answer in one place: which way a row goes at a split, what
a row's value is and what is done with it, which rows reach which leaf of a tree, how a store is built and which
leaf type a sampler takes. Every case then runs at the speed of the tuned one, the eight gaps of dec-B985 are
closed, the variance forest uses the mean forest's leaf map and row pass, test rows keep their leaf in each tree as
training rows do (dec-B990), the package's own pnorm is the one pnorm (dec-B986), and checks fail when a new case
takes a slow copy.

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
  [`finalizeTotalFits`](../../src/bartcore/chain.hpp)) and the eight C sum kernels with one header. On its
  branch the sweep asks one function, `treeFitByRow`, whether a tree's fit at a row is gathered through the leaf map
  (constant leaves) or read from a dense slab (linear and gp leaves); off the sweep, four sites still make that
  choice by hand: [`addTreeFitsToTotal`](../../src/bartcore/chain.hpp),
  [`subtractTreeFitsFromTotal`](../../src/bartcore/chain.hpp), [`forestTreeFits`](../../src/bartcore/chain.hpp)
  and the dense branch of [`rebuildTotalFitsFromTrees`](../../src/bartcore/chain.hpp) (single-precision review,
  F5, read at S0's tip 739fcd686). They run at setters, restores, the prior draw and warm starts.
- **Kept or live trees.** Eight replay loops in chain.hpp
  ([`predictFromSavedSample`](../../src/bartcore/chain.hpp), [`predictFromCurrentTrees`](../../src/bartcore/chain.hpp),
  their `Multi` twins, the per-forest pair and [`predictVariance`](../../src/bartcore/chain.hpp)) and three Sampler
  entries ([`predictColumns`](../../src/bartcore/sampler.hpp), [`predictPerForestColumns`](../../src/bartcore/sampler.hpp),
  [`predictVarianceColumns`](../../src/bartcore/sampler.hpp)); the variance entry has no live-tree branch, which
  is gap 4. Two kinds of tree and two kinds of data meet there: test rows during a sweep walk live `Tree`s over the
  store's codes ([`findBottomNodeForRow`](../../src/bartcore/tree.hpp)), threaded above
  `testFitParallelCutoff` by [`routeTestRows`](../../src/bartcore/chain.hpp) on the C thread manager; `predict`
  replays flattened trees ([`FlatNode`](../../src/bartcore/tree.hpp), a double cut value) over new data, through
  [`DoubleCells`](../../src/bartcore/tree.hpp) (raw doubles, missing tested before the cut) or
  [`CodeCells`](../../src/bartcore/tree.hpp) (codes against `codeThresholdBelow`), threaded above
  `predictParallelCutoff`. Linear and gp leaves give a value a row, not a leaf
  (`fitForTestObservationForNode`).
- **The variance forest.** [`VarianceForest`](../../src/bartcore/chain.hpp) keeps a factor a row a tree
  ([`factorByTree`](../../src/bartcore/chain.hpp), 8 bytes), which is the only live store of the variance leaf
  values: [`recoverVarianceLeafValues`](../../src/bartcore/chain.hpp) reads a leaf's value from its first row's
  slot, and the predictor-mutation rollback restores the state by restoring the partition alone
  ([`repartitionTrees`](../../src/bartcore/chain.hpp)). It forms each tree's residual with two divisions and a
  square root a row ([`formTreeResidual`](../../src/bartcore/chain.hpp)), and its leaf
  ([`ConstantVarianceLeaf`](../../src/bartcore/model.hpp), concept [`ScaleLeafModel`](../../src/bartcore/model.hpp))
  walks its rows again each time it is scored, counting a positive-weight row once (w times under frequency
  weights) and adding w r^2. A variance tree costs 2.6 to 3.4 times a mean tree.
- **Linear leaves.** [`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp) reads the
  covariate count from the object at every row.
- **Stores and leaf types.** Four Sampler constructors build the store; the two for several forests and multinomial
  go through [`denseCreationPredictorSource`](../../src/bartcore/data.hpp), which drops sparse columns (gap 5).
  [`createSamplerOverStore`](../../src/bartcore/facade.hpp) repeats [`createSampler`](../../src/bartcore/facade.hpp)'s
  choice of leaf type without the single and monotone arms (gap 6). The two factories for several forests and
  multinomial, [`createAmplitudeSampler`](../../src/bartcore/facade.hpp) and
  [`createMultinomialSampler`](../../src/bartcore/facade.hpp), keep their own refusal lists (`numVarianceTrees`,
  trials, monotone) beside the helpers the other two call (`varianceForestIsRefused`, `trialsAreRefused`,
  `monotoneConstraintIsActive`).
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
| `StoreRow`, `WarmRows`, `AddToLeaf<LeafSum>` | what is done with a value | S7a (its row-to-node map becomes a functor); S7b (a count vector in place of the weights); S7c adds a third `LeafSum`; S9 retimes `WarmRows` |
| `LeafBanks` (`count = 4`) | the one owner of the bank count | S7a (I1) makes the count a template parameter with 4 as the package's value, so a test can build 8; S7's eight-bank trial changes only that value |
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
  whichever lands second rebases. Its diff was read for files and for pnorm and `pgSeriesCoefficient`, not hunk by
  hunk against S7 and S9; the builder of whichever lands second does that. The latent-draw audit (D3) follows its
  merge.
- **float32-residual-fused-pass** (S0): chain.hpp, tree.hpp, combiner.hpp, facade.hpp, moments.c, rowpass.hpp.
  Every slice here but S1a, S10 and S12 waits for it.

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
- **D2. The stored test-row leaf map, before 1.0-0 (S4b), ruled (dec-B990).** The engine keeps, per chain, each
  test row's leaf in each tree, rebuilt when a tree changes, when the test rows are replaced and when a state is
  restored, and the test fits are formed from it. It is scratch, derived from the trees and the test rows, so it
  moves no draw. Built in landing E beside S4's block routing. The cost: 4 bytes a test row a tree a chain (80 MB
  a chain at 100,000 test rows and 200 trees), its tests, and S4b's hours. The alternative was after 1.0-0, as this
  plan first had it (C6).
- **D3. The latent-draw audit, before 1.0-0 ([The latent-draw audit](#the-latent-draw-audit)), ruled
  (dec-B989).** Once approximate-draws-s3, the exact part of approximate-draws, is on main, two independent
  readers, one for design and one for speed on the machine, audit the latent-draw loops with timed prototypes, and
  their findings come to the maintainer. The alternatives were a short reading after the merge, as this plan first
  had it, and the audit now, over code the merge replaces.

A call for the maintainer, small, from D2: whether the map's memory is stated where a user reads. Recommended: no
switch and no help text, as the training rows' map, the same size a row, has neither; the hazard fit's memory
projection, which warns before a fit runs out of memory, counts it (S4b). The alternative: one sentence in
`bart`'s help under `x.test`, or a switch to drop the map. The builder brings it with the branch if not ruled first.

Settled by the coordinator for this plan (2026-12-20), from the critique's questions:

- **Thread cutoffs.** After S4, `testFitParallelCutoff` and `predictParallelCutoff` are re-measured and the
  measured defaults adopted (S4's last step); dec-B765 governs any change to how the threads run.
- **Monotone leaves on the fold path.** If an R door reaches a fold with a monotone constraint, S6 enables it with a
  test; if none does, S6 builds no arm for it and says so. None does (S6).
- **bench-sampler** runs once a landing, not once a slice.
- (The stored test-row leaf map was settled here as after 1.0-0; dec-B990 overturns that: D2.)

Settled here, each with its alternative. C1 to C14 are the synthesis's implementation calls
(scratch/abstraction-audit/synthesis/decisions.md, I1 to I14); four are changed (C2, C5, C11, C13), with the
evidence; C6 is overturned by D2. C15 and C16 move two items of the synthesis's slice outline; C17 and C18 are
S12's; C19 to C22 come from the critique; C23 to C27 are S4b's and the audit's (amendment of 2026-12-21).

- **C1 (I1). Values stay pure; every write is a consumer's; `LeafBanks` owns the bank count, and scoring in place
  uses it.** Alternative: a value that writes a second array as it is formed (the design lens's `ProductRolled`).
  The machine lens's first eight-bank trial silently dropped four banks because scoring named its banks by hand.
- **C2 (I2), changed. The variance roll stores r = (w / c) e^2 / s^2 of the other trees and multiplies it in
  place,** one array restarted each sweep, **and the variance leaf sums it against its own count vector c:** c = 0
  for a zero weight, 1 for a positive precision weight, w for a frequency weight (r = 0 where c = 0). The node pair
  (sum c, sum c r) is then today's (n, ssr) of `ConstantVarianceLeaf::accumulate`. The synthesis's r = w e^2 / s^2
  summed with the weights, as `AddToLeaf<LeafSum::weightAndResponse>` sums, counts sum w where today counts rows,
  and under frequency weights puts w into ssr twice (critique; read in model.hpp). Alternative: a precision array
  plus the squared-residual array, one stream more.
- **C3 (I3). Two passes against one below 20,000 rows is timed (5,000 and 20,000 rows, double and single), and a
  row cutoff is adopted only if both machines gain;** it then joins S7, since it moves small default fits.
  Alternative: the combined pass everywhere.
- **C4 (I4). One portable block-mask partition loop; the NEON and AVX2 partition kernels go, with no per-ISA mask
  function.** Block width 32 or 64 is chosen by S2's sweep timing on both machines. Alternative: a dense-numeric mask
  chosen by instruction set. Loop alone on x86, AVX2 wins only near 200 rows (1.27 against 1.33 ns, 1.44 against
  1.72). If numeric at 200 rows still loses more than 2 percent on x86 at both widths, C4 flips to that
  alternative, a dense-numeric mask in src/misc chosen by instruction set behind the row test (src/bartcore stays
  free of intrinsics), and the reviewer sees the figure before it is built.
- **C5 (I5), changed. Sparse columns take the plain two-pointer loop, chosen by the row test's type, written in
  C++ over the row test; [`misc_partitionIndicesSparse`](../../src/misc/partition.c) goes with the rest of the C
  partition files.** The synthesis kept "today's loop", which is that C function. It is the same pairing as
  [`partitionByPredicate`](../../src/bartcore/tree.hpp) (each swaps the k-th misplaced row from the left with the
  k-th from the right), so keeping it in C keeps a copy for no reason. A portable bit count for
  [`SparseColumnData`](../../src/bartcore/data.hpp) is timed in S9, not after 1.0-0: it moves no draw, at R's x86
  baseline `std::popcount` is a library call in every sparse read (machine lens), and nothing about it needs the
  release. The two loops end differently in form, so S2's permutation test runs the C function as an oracle on
  the commit before it is deleted. Alternative: keep the C function until after 1.0-0.
- **C6 (I6), overturned by D2. Test rows are routed by blocks through the row test (S4), and a stored test-row leaf
  map is kept as well (S4b).** I6 routed them without the map and left the map for after 1.0-0; the maintainer
  ruled it in (dec-B990). The machine lens's prototype, one round: at 100,000 training and 100,000 test rows a
  sweep takes 83.1 ms on x86 today, 25.8 with block routing and 13.9 with the map (arm64 101.0, 25.8 and 15.9;
  13.3 with no test rows).
- **C7 (I7). The AVX add file stays;** a portable batch is 20 percent slower at 1,000 elements and gcc does not
  vectorize the plain loop at -O2. **The SSE2 add file goes** (S8): it is the plain C file's source, unrolled by 4,
  compiled with a flag that is the x86-64 baseline; its one difference is that the plain file returns early on a
  zero multiplier, which S8 checks no engine caller reaches with a non-finite vector. **The NEON add file is timed
  in S8** against the plain loop on arm64 (benchmarks/kernels, 200, 1,000 and 100,000 elements) and stays only if it
  gains at least 2 percent at a size the engine calls it with. Alternative: drop all dispatch.
- **C8 (I8). The covariate count is a template parameter for 1 to 4 with one general body, under a forced-unroll
  macro;** without it gcc is 10 percent slower at 3 covariates. Alternative: locals under a run-time count, which gain
  nothing.
- **C9 (I9). The store build lands in S6, after host-neutral-engine.** If host-neutral-engine is not ready when S4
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
  the code-comment rule forbids. Its intent is kept where a ruling may be cited: each refused cell of
  docs/design/feature-matrix.md carries its reason, and benchmarks/R/composition-matrix.R, which already pins every
  refusal's words against that file, fails on a refused cell with no reason (S11b).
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
- **C19. The variance leaf values become a per-node table, state as the mean forest's leaf table is; the leaf map
  is scratch** (S7b). Today the per-row factors are the only store of those values, so they cannot be dropped
  without one. Alternative: keep the per-row factors beside the map, 8 bytes a row a tree, which keeps the stream
  S7b exists to remove.
- **C20. The replay's combiner is a callback on (leaf, rows, count),** so linear and gp leaves, which give a value
  a row, use the same replay (S4). Alternative: an `Add{out}` of a leaf value, with function leaves keeping a hand
  walk, which would be the next copy.
- **C21. The four factories share one refusal function; the two for several forests and multinomial do not go
  through the leaf chooser,** because each has one leaf type and one stored type, and a chooser with one arm
  chooses nothing; they join it when a second leaf or storage reaches them (S6). Alternative: all four through
  `withLeaf`, with a one-arm instantiation for two.
- **C22. The two sums of squares the engine calls (`misc_computeSumOfSquaredResiduals` and its weighted twin, once
  a sweep) are decided at S7's start:** folding them into the total-fit pass as a consumer is timed there and
  joins S7c if both machines gain 2 percent, since it moves draws; otherwise they stay in C, a pass a sweep
  against the trees' passes a tree. Alternative: decide after 1.0-0, which would move released draws.
- **C23. A tree's test map is rebuilt when it is read, not when the tree changes:** each tree carries a stale mark,
  and a sweep that records test fits rebuilds the marked trees' maps through S4's routing, with a combiner that
  writes each row's leaf (the prototype's form, which re-routed only trees whose step was taken). Test fits are
  formed only on recorded sweeps, so burn-in and thinned sweeps rebuild nothing. Alternatives: rebuild after each
  accepted move, which does the work on sweeps that never read it; or re-route only the moved node's test rows,
  which needs each leaf's list of test rows, a second partition to keep current.
- **C24. Which sites mark the map, conservatively:** a step taken on tree t (any leaf kind, as the prototype
  marks), and every site that rewrites tree t outside the moves (for constant leaves, the sites that call
  [`rebuildLeafOf`](../../src/bartcore/chain.hpp) or set [`leafOfStale`](../../src/bartcore/chain.hpp); for linear
  and gp leaves, the same sites, which have no training map), mark tree t's test map; `setTestPredictor` (all
  columns or one), `setTestPredictorAndOffset`, `setData`, `setCutPoints`, a `setPredictor` that moves cut points,
  `setState`, warm starts and a resized test set mark every tree; `setTestOffset` marks none. Some marks rebuild a
  map that did not change (a training row moved, the tree did not), at the cost S4 alone pays for every tree on
  every recorded sweep. Alternative: mark only where a tree's structure, a rule or the test codes change, which
  rebuilds less and turns one missed site into a wrong test fit. The debug check of S4b catches a missed mark in
  tests/cpp either way.
- **C25. The single-precision review's F5 lands in S4b:** the four off-sweep sites that choose gathered or dense by
  hand take S0's `treeFitByRow` and a consumer, and the test map adds its test-row twin, so a tree's fit at a set of
  rows through a map is chosen in one place for training and test rows. Alternatives: S9's small fixes, which share
  no code with it; or a board note after 1.0-0, which leaves the copies.
- **C26. S4b's hours follow the plan's rule as the thread cutoffs do:** with no critique figure, the plan's own is
  used (9 to 12, and 1 to 2 for F5). Alternative: the critique's 1.6 to 1.9 times for first estimates, 16 to 27.
- **C27. Nothing waits for the latent-draw audit (D3).** Its findings ruled in become slices: a neutral one is a
  landing of its own after the audit; one that moves draws joins S7 if ruled before S7's timings start, so draws
  still move once, and otherwise lands alone with its own re-record. Alternative: hold S7 for the audit's rulings,
  which puts approximate-draws-s3's merge and the audit on the critical path.

## Constraints

- Default draws stay bitwise in every slice but S7; S7 moves them once. The bitwise gates are the reference build's
  (arm64); x86 hashes are printed beside the timings and a difference goes to the reviewer, but they are not a
  landing gate (dec-B769). The bench rule below follows this.
- Engine code stays R-agnostic, Doxygen in the LLVM house style; no intrinsics in src/bartcore; no development-build
  state objects are owed (compatibility is owed to 0.9-34 only).
- Out of scope, after 1.0-0: forest set-up shared across forest kinds and one forest type for both kinds (dec-B764,
  dec-B987); dec-B763 and dec-B767; the refusals R7, R8 and the others of inventory.md that are not among the
  eight; a monotone constraint on xbart's folds (no R door builds one, S6).
- Every user-visible message follows dec-B920 (plain words, base R's messages as the model).

## Order

| landing | slices | tier | draws | waits for | hours (larger estimate) |
|---|---|---|---|---|---|
| A | S0, its own plan | engine | single precision only | in flight | its plan's |
| B | S11a bench-cells.R | gate-only | none | nothing (before C; it may land before A) | 5-8 |
| C | S2 row test; S8 src/misc; S11b source check, cell test, refusal reasons | engine (S11b gate-only) | none | A, B | 23-38 |
| D | S12 pnorm; S3 covariate count; S9 small loop fixes | engine | none | C (S9's sparse timing) | 14-24 |
| E | S4 replay and routing; S4b test-row leaf map and F5; then the thread cutoffs | engine | none | C | 26-37 |
| F | S5 several forests' test rows | engine, R surface | none | E | 10-14 |
| G | host-neutral-engine, its own plan | engine | none | when ready | its plan's |
| H | S1b per-column n.cuts; S6 store build and leaf chooser | engine (S1b R surface) | none | G; S0's D1 for single | 18-29 |
| I | S7 the draw-moving landing; S11c cost table | engine, shifting | every fit, once | C, D, E (S4 alone) | 39-56 |
| - | S1a survival sparse, multinomial subset | R surface | none | nothing; outside the engine queue | 3-5 |
| - | S10 R per-call costs | R surface | none | with Order 45 | Order 45's |
| - | the latent-draw audit (D3) | reading, no landing | none | approximate-draws-s3 on main | under 10, outside the totals |

- Landings are serial in the order shown, except that F, G (with H after it) and I go in whichever order is ready
  first (S7 needs S4, not S5, and not host-neutral-engine), and approximate-draws-s3 lands between any two when
  ready. The critical path is B, C, D, E, I, about 107 to 163 hours. The latent-draw audit reads main once
  approximate-draws-s3 is merged, beside whatever landing is in progress, and nothing waits for it (C27); its timed
  prototypes take the machines as a landing's bench does, so they are not run while one runs.
- Within a landing the slices are built on one branch in slice order and merged once. S11b is written against S2's
  types and reviewed at the gate-only tier.
- S12 is independent of every row slice; it rides in D to save a serial review and CI cycle (README, "Process by
  risk", batches small engine items), and it rebases one hunk of tests/cpp/Makefile against host-neutral-engine's.
- Calendar time waiting for the x86 box's lock is not in the hours; one audit lost an hour or more to it.

## Slices

Batteries, used below by name (exact commands under [Verification](#verification)):

- **Neutral battery**: tests/cpp plain and under ASan+UBSan; the full tinytest suite in one process; the equivalence
  trio `--bitwise`; the four arm64 snapshot files unchanged; the cheap chain (lintr::lint_package, air, rc-codoc,
  win-drift, check-lint-rule, doc-freshness, verify-anchors).
- **Shifting battery**: the neutral battery's tests, then the snapshot files regenerated by replaying whole files,
  the three equivalence baselines re-recorded with their MANIFEST rows naming the oracle (rule P17), the new
  baselines compared in statistical mode against the previous ones, and the exact gates named in the slice.
- **Bench rule**: bench-cells.R (S11a) on both machines, main against the branch, arms alternated by process; x86 the
  minimum over 5 rounds, arm64 the median over 9 (its minima move with the clock). The audit measured up to 5
  percent between runs of one library on the laptop, so a cell is judged on the interval bench-cells.R prints for
  B/A (from the paired rounds), not the point: a named cell passes when the interval's upper end is below 1.02, a
  target cell when it is below 0.98; when an interval straddles its bar the cell is run again with twice the rounds,
  and one that still straddles goes to the reviewer. The lens figures are expectations, not bars; a target cell that
  gives less than half its expected gain goes to the reviewer with a profile. For neutral slices the fitted-value
  hashes equal main's on arm64; x86 hashes are read, not gated (Constraints).
- **bench-sampler**: once a landing that touches a sweep (C, D, E, H, I), not once a slice: bench-sampler.R compare
  against the current baseline on a quiet laptop, maintainer-run. When the run shows a sweep faster, its CSV becomes
  the baseline (a MANIFEST row), so a later landing is not compared against a slower main; the baseline on main
  today is bench-sampler-127f04ee.csv.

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
- **Tier:** engine (it changes the routine every latent draw calls). **Draws:** none on the reference host (proof
  above; the grid pins it bitwise). Elsewhere a compiler that fuses a product and an add where R's own build did not
  could differ from R's pnorm in a last bit; the 1e-13 gate allows that, and the package's pnorm is then the one every
  caller gets. **RNG class:** neutral.
- **Gates:** the neutral battery; `make r-math-symbols standalone-math` in tests/cpp; the grid bitwise on the
  reference host, run there by the builder and the reviewer (CI's tests/cpp runs it at relative 1e-13).
- **Bench:** logistic, ordinal, nbinom and multinomial at 5,000 rows, 75 trees; target 0.91 to 0.96 (the audit's 4 to 9
  percent).
- **Mutants:** a scaling product changed (`0.0625` to `0.125` with `* 8.0`: the two splits give the same value in
  exact arithmetic, so only the bitwise grid on the reference host kills it, never the 1e-13 gate); `swap_tail` dropped; `ext_pnorm` under R
  routed back to `Rf_pnorm5` (the symbol check must fail); prefix.h's `pnorm5` mapping removed with the old copy
  restored (the standalone one-pnorm check must fail).
- **Board:** closes engine-own-pnorm (31.5) and arm 5's pnorm half of 31. **Hours:** 3 to 5 (critique 4 to 8).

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
  (599 lines of C); the partition half of simd.c's table and its five build rules (S2 owns these; S8 takes the
  flags they leave unused). The prediction loops of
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
  the tuple against the naive two-pointer loop, n from 0 to 400, every split share, under ASan+UBSan, and, on the
  commit before the C files are deleted, against `misc_partitionIndicesSparse` as well (C5), its result kept in the
  slice log; the `test-engine-constants.R` pin on the root's two orders still holding; test-simd.R narrowed to the
  vector adds, with the count floors CI holds it to (check-standard.yaml, exact-gates.yaml, sanitizers.yaml) and
  their comments checked against what is left.
- **Bench:** numeric, 5% missing (each direction), factors of 10 and 80 levels, sparse at 5% filled; 200, 5,000 and
  100,000 rows; 75 trees. Targets: missing and factors (x86 / arm64 lens figures 0.57-0.69 / 0.61-0.76 and
  0.49-0.54 / 0.49-0.59). Numeric must not lose at 200 rows by more than 2 percent; block width is the one of 32 and
  64 that passes on both machines, 64 where both do. If neither passes on x86, C4's fallback applies.
- **Mutants:** the pairing changed (the k-th left miss swapped with the (k+1)-th right); the missing-left offset
  dropped; a mask bit shifted (`code + 1`); the tail loop skipped; the identity rewrite extended to columns with
  missing values (the trio's `missing` scenario must fail).
- **Stacks on:** S0 (tree.hpp's leaf sums). **Board:** closes missing-fast-partition (43.4), its rng note changed
  to neutral. **Hours:** 7 to 9 (critique 10 to 16: the width timed on both machines, the 200-row risk).

### S8. src/misc without per-instruction-set kernels

- **Removes:** the moments code with no caller in the package and moments_sse2.c (W13; about 1,500 lines with what
  S0 left of moments.c, keeping the two sums of squares the engine calls; their only other caller is
  benchmarks/kernels/bench.c, and C22 decides them at S7); the per-ISA flags only the deleted files needed (SSE4.1,
  AVX2) from configure.ac's checks, src/misc/Makefile and the Windows files; linearAlgebra_sse2.c (C7). simd.c keeps
  the add table, AVX and the plain loop, and NEON if its timing keeps it (C7). benchmarks/kernels drops its partition and moments cells, and
  docs/design/kernel-vocabulary.md is rewritten to what is left.
- **Tier:** engine (build flags). **Draws:** none. **RNG class:** neutral.
- **Gates:** the neutral battery; `autoreconf -i` if configure.ac changes, then a `--preclean` install; win-drift;
  CI check-standard on its six configurations, since the build flags change; if the NEON file goes,
  check-standard.yaml's arm64 step that asserts a SIMD level and test-simd.R's floors are revised with it.
- **Bench:** benchmarks/kernels' add cells, NEON against the plain loop on arm64 (C7).
- **Mutants:** none beyond the battery; the review reads the build files on both platforms.
- **Stacks on:** S0, S2. **Hours:** 4 to 8 (critique 5 to 10: configure, Windows, six CI configurations, the floors).

### S3. The leaf-covariate count fixed at compile time

- **States once:** the number of covariates, as a template parameter `q` of one body for q from 1 to 4, a general
  body above; the cached and uncached forms become one body with a `bool` parameter. `BARTCORE_UNROLL` (gcc
  `#pragma GCC unroll`, clang `loop unroll(full)`, nothing elsewhere) sits beside `BARTCORE_ALWAYS_INLINE`.
- **Removes:** the two hand loops of [`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp)
  (about +45 -40).
- **First, one timing.** S7d (linear-leaf-square-root-factor.md, slice S2, filed as linear-leaf-sums-accumulator)
  puts register accumulators, fixed-size for small covariate counts, into these same loops. Before S3 is built, the
  two prototypes that exist, the machine lens's template (scratch/abstraction-audit/machine/plin) and the linear
  plan's copyfast (benchmarks/kernels/linear_leaf_factor.cpp), are timed in the same cells on both machines. S3's
  bodies are then written so that S7d's accumulators go inside them (S7d becomes the accumulators in S3's bodies,
  or closes if S3's template already takes their gain); the loop is never written twice.

```cpp
// today: q read at every row                    // after
for (j = 0; j < numCovariates_; ++j) ...           withCount(numCovariates_, [&]<std::size_t q> {
                                                     cached ? sumRowsOf<q, false>(...) : sumRowsOf<q, true>(...); });
```

- **Tier:** engine. **Draws:** none (the statements and their order are today's). **RNG class:** neutral.
- **Gates:** the neutral battery; hashes equal main for 1 to 4 covariates and for 6 (the general body), on both
  machines; a tests/cpp test of the general body against the fixed ones on the same rows.
- **Bench:** the prototype timing above, then linear leaves, 1 and 3 covariates, 200, 5,000 and 100,000 rows; gcc x86 with and without the unroll.
  Targets: x86 0.40-0.70, arm64 0.24-0.47.
- **Mutants:** the dispatch off by one (q + 1 sent to the body for q); the symmetric fill of the crossproduct dropped;
  the projection not zeroed on the cached path.
- **Stacks on:** S0 (the macro's home). **Board:** reshapes linear-leaf-sums-accumulator (58): C16.
  **Hours:** 4 to 5 with the prototype timing (critique 4 to 6).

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
  **Hours:** 4 to 6 (critique 6 to 10: four fixes, the prefetch and bit-count timings).

### S4. One replay: for each leaf, these rows

- **States once:** "for each leaf of each tree of a forest, the rows that reach it", over kept or live trees, with
  the leaf values added or multiplied in. `forEachTree(source, forest, ...)` with `KeptTrees{slot}` or `LiveTrees{}`;
  a tree takes a block of rows to its leaves (`routeRows`, 4-byte row numbers) and hands each leaf to the combiner as
  (leaf, rows, count) (C20): `Add{out}` and `Multiply{out}` for constant and variance leaves, and the leaf's own
  per-row fit (`fitForTestObservationForNode`) for linear and gp leaves.
- **The row tests it routes by.** Live trees over the store's codes use S2's tests. Flattened trees over new data
  get their own tuple members, `FlatAboveCut<DoubleCells>`, `FlatAboveCut<CodeCells>` and `FlatInMask` over each
  (today's [`DoubleCells`](../../src/bartcore/tree.hpp) and [`CodeCells`](../../src/bartcore/tree.hpp), the double
  cut value and `codeThresholdBelow` as now), with today's rules: a missing cell is tested before the cut and sent
  by the node's flag, and a pooled mask clamps a code past its words. They join S2's `std::tuple`, so `withRowTest` is the one place storage and rule kind
  are looked up for predict too (predict's own `column.codes() != nullptr` choice goes), and the permutation test
  covers them.
- **Threads.** Routing stays threaded as today (each worker's range of test rows, or of new rows above the predict
  cutoff, routed in blocks), so results stay byte-identical at any thread count. dec-B765 (board item
  one-thread-mechanism) moves this site to a persistent C++ pool gated on a timing at the routing cutoff; S4 adds no
  thread mechanism of its own. Whichever lands second rebases; if one-thread-mechanism lands after S4, its timing is
  taken with S4's cheaper rows.
- **Last step, the thread cutoffs (settled above).** Block routing makes a row 3 to 4 times cheaper, and S4b's map
  leaves a recorded sweep only a gather and the re-routing of changed trees, so the measured defaults go stale. After
  the replay and S4b are in, benchmarks/R/constant-testfit-parallel-cutoff.R and
  constant-predict-parallel-cutoff.R re-measure `testFitParallelCutoff` (65,536 today) and `predictParallelCutoff`
  (50,000) on both machines, and the measured values become the defaults, in every place a default is written
  (`dbartsControl`, the class prototype in R/A_class.R, `SamplerOptions`, `Sampler::predictParallelCutoff`, the
  bridge's control struct, man/dbartsControl.Rd), with a NEWS line. Both controls are new since 0.9-34 (its
  `dbartsControl` has no such argument, run) and inst/NEWS.Rd does not name them today, so the NEWS line goes where
  the 1.0-0 entry introduces them; if NEWS still names neither when S4 lands, the line conflicts with the NEWS scope
  rule (nothing that never reached a release) and the builder raises it rather than writing a line about an
  unreleased default.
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
  several forests, multinomial, variance, constant, linear and gp leaves, double and code columns with missing
  values; test fits bitwise for `test =`; both bitwise at 1, 2 and 4 threads above each cutoff; the permutation test
  over the flat tests. A new tinytest: a sampler with a variance
  forest and no kept trees returns means and variances in the shape a sampler with kept trees returns (dec-B985).
  Test-row counts not a multiple of the block (1,001).
- **Bench:** `test =` at 1,000 and 100,000 training and test rows, numeric and factor (target x86 0.31-0.37, arm64
  0.26-0.33); `predict` at 100,000 rows, numeric and factor (target 0.34-0.54 / 0.28-0.45).
- **Mutants:** the variance combiner adding instead of multiplying; the live source reading saved slot 0; the last
  partial block skipped; the mean forest's scale and shift applied twice; a missing cell sent right where its node
  sends it left (flat double cells); a linear leaf given its leaf value instead of its per-row fit; a worker's range
  one row short.
- **Stacks on:** S2. **Board:** closes variance-predict-live-trees (43.5); clears dec-B763's way (two predict entries);
  touches one-thread-mechanism's site. **Hours:** 12 to 15, and 2 to 3 for the cutoffs (critique 14 to 20 for the
  replay: the flat tests, function leaves and threads).

### S4b. The test-row leaf map (D2, dec-B990), and F5

Built on S4's branch in landing E, after the replay and before the thread cutoffs.

- **States once:** where each test row is in each tree, per chain, beside the training rows' map: `testLeafOf`,
  4-byte leaf numbers laid out as `leafOf` is (tree t's block at `t * nTest`), with one stale mark a tree (C23,
  C24). Every tree a chain holds has one: each forest's of several (S5 then forms each forest's test fits from it),
  each multinomial category's, the variance forest's. And a tree's fit at a set of rows through a map, chosen once
  for training and test rows: S0's `treeFitByRow` and a test-row twin, each giving a `GatheredFit` over the map for
  constant leaves and, for linear and gp leaves, the leaf's own per-row fit at the mapped leaf
  (`fitForTestObservationForNode`, no routing). A variance tree's test factor is gathered from the same leaf values
  S4's replay reads, and from S7b's table once that lands (C19).
- **Test fits from it.** A sweep that records test fits rebuilds the marked trees' maps and gathers every tree's fit
  into the forest's test total in tree order, as today's per-tree add does, so each test row takes the same
  additions (products, for the variance forest) in the same order and the fits are bitwise today's.
- **Rebuilt through S4.** A marked tree's map is rebuilt by S4's `routeRows` with a combiner, `RecordLeaf{map}`,
  that writes the leaf of each row it is handed; S4b writes no routing loop. Threaded as S4 routes (each worker's
  range of test rows, then the gather by the same ranges), so maps and fits are byte-identical at any thread count.
- **F5 (C25).** [`addTreeFitsToTotal`](../../src/bartcore/chain.hpp),
  [`subtractTreeFitsFromTotal`](../../src/bartcore/chain.hpp) and [`forestTreeFits`](../../src/bartcore/chain.hpp)
  take `treeFitByRow` and a consumer (an add, a subtract, a store);
  [`rebuildForestTotalFits`](../../src/bartcore/chain.hpp)'s four trees a pass take four `treeFitByRow` values, so
  it serves every leaf kind and [`rebuildTotalFitsFromTrees`](../../src/bartcore/chain.hpp) loses its dense branch.
  Each row takes the same operations in the same order, so no value moves.
- **The hazard projection.** [`hazardFitBytes`](../../R/dbarts.R) counts the map: a held-out row takes 4 bytes
  more a tree a chain, and its comment says so. It is the package's one memory projection; the help's call is
  D2's note.
- **Removes:** routing every test row through every tree at every recorded sweep (only marked trees route); the
  constant leaves' per-tree test buffer (`currTestFits`) and its add, the gather writing into the total; F5's four
  hand-made choices. About 150 engine lines in and 60 out (this plan's estimate).
- **Tier:** engine. **Draws:** none; the map is scratch, derived from the trees and the test rows, never saved, so
  the state format does not change; test fits bitwise. **RNG class:** neutral. **Memory:** 4 bytes a test row a tree
  a chain, every forest's trees counted (80 MB a chain at 100,000 test rows and 200 trees, beside 800 MB a chain of
  kept test fits at 1,000 draws).
- **Gates:** the neutral battery. Draws and test fits bitwise against main on the reference build, with recorded
  sweeps after each of: `setTestPredictor` with every column, with one column, to fewer and to more rows, to none
  and back; `setTestPredictorAndOffset`; `setTestOffset`; `setData` with new test rows; `setCutPoints`; an accepted
  and a refused `setPredictor`; `setState` from a state stored mid-run (restore) and a warm start; with burn-in and
  `n.thin = 5`; one forest, several (re-run in F once S5 lands), multinomial, a variance forest; constant, linear
  and gp leaves; 1, 2 and 4 threads above `testFitParallelCutoff`; test-row counts not a multiple of the block. A
  tests/cpp debug-build check, beside [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp), that at the
  end of each recorded sweep every unmarked tree's map equals a fresh routing, run over the same setter sequences.
  tests/cpp pins that F5's four sites give main's bytes for constant and linear leaves. test-hazard-memory.R
  with the new term.
- **Bench**, against S4's commit: `test =` at 1,000 and 100,000 training and test rows, numeric and factor (target
  at 100,000: x86 0.54, arm64 0.62, the prototype's 13.9 and 15.9 against 25.8 ms, one round; at 1,000 none
  stated); named cells, which must not lose: `test =` with `n.thin = 10`, the cells without test rows (a mark a
  taken step), and a loop of `setPredictor` calls on a linear-leaf sampler (F5's dense sites leave the vector add,
  which C7 found faster than a portable loop at 1,000 elements; a loss goes to the reviewer). Peak memory at
  100,000 test rows, 200 trees and 4 chains read against the expected 320 MB more.
- **Mutants:** no mark on a taken birth; no mark on a change move; `setState` marking nothing; `setTestPredictor`
  for one column marking nothing; `setCutPoints` marking nothing; the map kept at the old size after
  `setTestPredictor` with fewer rows; the rebuild skipping the last partial block; a worker's range one row short;
  the gather reading the training map at test rows; a linear leaf's test fit taken as its leaf value; F5's subtract
  written as an add.
- **Stacks on:** S4 (its routing and combiners). **Board:** closes test-row-leaf-map. **Hours:** 9 to 12 (storage and
  the rebuild 1.5 to 2; the marks at every site 2 to 3; fits for every leaf and forest kind 1.5 to 2; threads 1;
  tests 2 to 3; bench and the hazard projection 1), and 1 to 2 for F5 (C26).

### S5. Several forests' test rows

- **The change, engine:** the multipliers' basis is carried at the test rows (set with the test predictors, read
  from the test data as `predict(fit, newdata)` reads it); the combiner blends each forest's raw test fits, which
  each forest's test map gives (S4b), as it blends the training fits, and keeps each forest's test fits per kept draw beside the
  combined ones. [`testFitsAreDefined`](../../src/bartcore/chain.hpp) and the R refusal of `test =` go; the
  sampler's `$predict` returns the combined fits where it now refuses.
- **The change, R surface (D1, dec-B988):**
  - the fit carries each forest's fits at the test rows in the shape `forestFits` has at the training rows, and
    `extract(type = "forest", sample = "test")` returns them; its refusal in `extractForest` (R/generics.R) goes,
    and `contribution = TRUE` at the test rows uses the test bases, which the fit keeps;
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
    `keepForestFits`.
  - **A call for the maintainer, small:** the name of the per-forest test element. Recommended `forestFits.test`,
    following `yhat.test`, with `forestFits` unchanged; alternative `forestTestFits`. The builder brings it with the
    branch if not ruled first.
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
- **Stacks on:** S4, S4b. **Board:** closes several-forests-test-rows (43.8), reshaped onto S4 (C10). **Hours:** 10 to 13
  (critique 9 to 14, before the switch was ruled; the ruling adds the switch and its combinations).

### S1b. Per-column n.cuts with several forests

- **The change:** the refusal in host-neutral-engine's sampler_build.cpp (today
  [`refuseUnsupportedAmplitudeComposition`](../../src/R_interface_bartcore.cpp)) and its R twin go; the store already
  takes per-column caps for every model. Tests: `setCutPoints` and the state round trip under uneven caps; the
  refusal pin in test-bcf-creation.R is turned around; the Rd text.
- **Tier:** R surface. **Draws:** none. **Gates:** the touched test files, lint, air, doc-freshness, codoc.
- **Stacks on:** host-neutral-engine. **Board:** closes multiforest-per-column-ncuts (43.7). **Hours:** 2 to 3
  (critique 6 to 9 for S1a and S1b together). The premise that the store takes per-column caps for every model is the
  machine lens's and path-consistency's, not re-read here; the builder confirms it first.

### S6. One store build, one leaf chooser

- **States once:** building the store, in one private Sampler function the four constructors call, each reading
  [`creationPredictorSource`](../../src/bartcore/data.hpp); and the choice of leaf and stored type, in one
  function taking a generic lambda that makes the sampler, used by [`createSampler`](../../src/bartcore/facade.hpp)
  and [`createSamplerOverStore`](../../src/bartcore/facade.hpp); and which compositions are refused, in one function
  all four factories call, in place of the lists [`createAmplitudeSampler`](../../src/bartcore/facade.hpp) and
  [`createMultinomialSampler`](../../src/bartcore/facade.hpp) keep. Those two do not go through the leaf chooser
  (C21).
- **Monotone on the fold path (settled above).** No R door reaches a fold with a monotone constraint:
  [`createSamplerOverStore`](../../src/bartcore/facade.hpp) is reached only from `bartcore_createFromHandle`, which
  only xbart calls (through `bartcoreSamplerFromHandle`), and xbart builds its model without the monotone attribute
  (R/xbart.R) and has no `monotone` argument. So S6 builds no monotone arm for the store path: the chooser it shares
  refuses a monotone constraint there, as `createSamplerOverStore` does today, and a tests/cpp case pins the
  refusal. A monotone xbart would be a new capability, after 1.0-0 if wanted.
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
  setters and predict; `xbart(storage = "single")` honored if S0's D1 keeps single, with its tests;
  composition-matrix.R with the lifted cells turned around in feature-matrix.md.
- **Mutants:** the multinomial constructor reverting to the dense view; the store path accepting a monotone
  constraint (the pin must fail); the single arm dropped; the multinomial factory skipping the shared refusal for a
  variance forest.
- **Stacks on:** host-neutral-engine; S0's D1. **Board:** closes sparse-every-forest-model (43.6), and
  xbart-storage-single (43.9) if S0's D1 keeps single (if not, 43.9 is an R-surface removal of the argument in this
  landing). It takes the constructors out of dec-B763's and dec-B767's way. **Hours:** 12 to 16 (critique 15 to 25:
  about 60 call sites, refusals lifted with state, setter and predict tests, the four factories).

### S7. The draw-moving landing

One feature, merged once; the shifting battery runs once, at its end. Slice order: S7c's timings first (C3, C15,
C16 and C22; they decide what joins), then S7a, S7b, S7c, S7d.

**S7a, scoring a proposal in place.**

- **States once:** a proposed split's two children's sums, from the row test, without moving a row; rows move only
  when the move is kept (6 to 21 percent of births and changes). Births and changes whose children are leaves, for
  every rule and storage S2 covers. The sums go through `AddToLeaf` and `LeafBanks`, which own the weighted kinds
  and the bank grouping ((b0 + b1) + b2) + b3 (C1): `AddToLeaf`'s row-to-node map becomes a functor, the leaf map
  for the row pass and the row test (two nodes, left and right) for scoring, and `LeafBanks` takes its count as a
  template parameter whose package value is 4. `SumScoringLeafModel` (arm 2's concept) admits the variance leaf
  once S7b lands.
- **Removes:** the reorder-and-restore around scoring in [`birthOrDeathMove`](../../src/bartcore/moves.hpp) and
  [`changeMove`](../../src/bartcore/moves.hpp) for covered proposals, with their
  [`snapshotSubtree`](../../src/bartcore/tree.hpp) copies.

```cpp
withRowTest(data, rule, [&](auto goesRight) {        // two nodes: 0 left, 1 right
  const AddToLeaf<kind, SideOf<decltype(goesRight)>> add{{goesRight}, weights, sums, weightSums};
  forEachBatch<decltype(sums)::count>(n, [&]<size_t... k>(size_t m, std::index_sequence<k...>) {
    (add(rows[m + k], k, y[rows[m + k]]), ...); }); });
```

**S7b, the variance forest on the leaf map and the row pass (inside its own forest type, dec-B987).**

- **States once:** where a row is in a variance tree (the mean forest's leaf map, 4 bytes) and how its value rolls:
  `r[i] * (h_j(i) * inverseNewH_{j-1}(i))`, a multiplicative sibling of `ResidualRolled` over two `GatheredFit`s
  (the second over a table of inverted leaf values, so no division a row), restarted from a fresh product at each
  sweep's first tree (C2). [`ConstantVarianceLeaf`](../../src/bartcore/model.hpp) scores from the node's
  (sum c, sum c r) through `AddToLeaf<LeafSum::weightAndResponse>` with the count vector c in place of the weights
  (C2): c is 0 for a zero weight, 1 for a positive precision weight, w for a frequency weight, built once at data
  setters, so the pair is today's (n, ssr).
- **Where the leaf values live (C19).** Each variance tree gets a per-node table of its leaf values, as the mean
  forest's `muByTree` is; it is state. The leaf map is scratch, rebuilt from the partitions. Today the per-row
  factors are the only live store of those values, so each path that reads them is restated against the table:
  - predictor-mutation validate (`revalidateVarianceTrees`) copies the table, maps and merges on the copy, and leaves
    the table untouched, so a refused change restores the state by the partition alone, as today;
  - the commit (`rebuildVarianceFactors`) installs the copy and rebuilds the map;
  - `setData` copies the table before the store resizes (today's `recoverVarianceParameters` step), and
    `refreshVarianceForest` merges and collapses on the copy, installs it and rebuilds the map;
  - `setState` and warm starts install the table from the flattened trees, and the saved-tree flatten reads it;
  - the variance trees' test map (S4b) gathers its factors from the table.
  An unoccupied bottom reads 1.0 when flattened, as today. No public route reaches one: the empty-leaf veto keeps
  live bottoms occupied, validate requires occupied bottoms, and `setState`, warm starts and `setData` merge or
  collapse empty ones (chain.hpp, `recoverVarianceLeafValues` and the assert in `refreshVarianceForest`). So the
  table changes no value there; S7b keeps the rule and an assert that it is unreachable, and pins it in tests/cpp.
  The saved state carries the variance leaf values in its flattened trees, not the per-row factors, so its format
  is expected not to change; the builder confirms it against the
  [`stateFormatVersion`](../../src/R_interface_bartcore.cpp) registry, and if a block changes the floor moves.
- **Removes:** [`formTreeResidual`](../../src/bartcore/chain.hpp), [`applyLeafFactor`](../../src/bartcore/chain.hpp),
  [`recoverVarianceLeafValues`](../../src/bartcore/chain.hpp) and its walk, the leaf's own row walk,
  [`ScaleLeafModel`](../../src/bartcore/model.hpp), and [`factorByTree`](../../src/bartcore/chain.hpp) with its 25
  uses (state install, mutation, re-anchoring, saved trees), each moved onto the table.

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
- The row cutoff of C3, if its timing admits it; eight banks (C15), if theirs does; the sums of squares folded into
  the total-fit pass (C22), if theirs does.

**S7d, linear-leaf sums (C16)**, only if its re-measure after S3 pays on both machines: the register accumulators
of linear-leaf-square-root-factor.md's slice S2 (linear-leaf-sums-accumulator), written inside S3's bodies, not as
a second loop (S3).

- **Tier:** engine, shifting. **Draws:** S7a every fit, in its last digits; S7b variance-forest fits; S7c weighted
  fits with fixed weights (arm 3), the Polya-Gamma families (A9), and fits below the cutoff (C3) or every fit (C15) if
  adopted; S7d linear-leaf fits. Of these only gaussian and probit
  fits, weighted or not, were ever released: run on the 0.9-34 release, `bart()` and `dbartsControl()` take no
  variance forest, storage, family or leaf argument.
- **Gates:** the shifting battery. Exact gates (quick): bd-balance.R (plain, weighted, constmissing, zeroweight),
  change-balance.R, swap-balance.R, categorical-exact.R, mask-redraw-exact.R for S7a; heteroscedastic-exact.R,
  aft-hetero-pit.R, frequency-exact.R for S7b; frequency-exact.R, negbin-exact.R, logistic-reference.R for S7c;
  linear-exact.R for S7d. Arm 2's comparison of the scoring pass against the reordering, made a standing tests/cpp
  check in the counters build (it was a one-off patch, scratch/hot-loop-audit/patches/arm2-check-on-arm2.patch): on
  every proposal, with `LeafBanks` built at 4 and at 8, over data spanning the row-test tuple (missing values sent
  left and right, factors, pooled factors, sparse) and the nine families, 200 and 5,000 rows (zero wrong counts, sum
  error under 1e-13 relative). For S7b, two deterministic tests/cpp pins in place of a comparison of means with
  main (which a flipped MH decision fails legitimately and near-unit weights pass wrongly): the node pair gives
  today's `accumulate()` (n, ssr), kept as a test-only reference, on the same rows under precision, frequency and
  zero weights, to rounding; and a refused `setPredictor` on a heteroscedastic sampler leaves the leaf values and
  s^2(x) bitwise as before. A debug-build check that the rolled product matches a fresh one at the
  end of each sweep within a stated bound (beside [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp)).
- **Bench**, against the tip S7 branches from (expectations from the machine lens, divided by its row-test-alone
  figures): 75 + 40, 200 + 40 and 1 + 40 at 5,000 and 100,000 rows (200 + 40, all of S7: x86 0.49-0.60, arm64
  0.62-0.71); numeric, 5% missing and factor10 at 5,000 and 100,000 rows for S7a (x86 0.72-0.91, arm64 0.79-0.96);
  gaussian, weighted and probit at 200, 5,000 and 100,000 rows; weighted gaussian for arm 3 (about 0.93); logistic
  and nbinom for A9 (0.96-0.98). C3's cells: 5,000 and 20,000 rows, double and single,
  two passes against one. C15's cell: four chains, 100,000 rows, x86.
- **Mutants:** S7a: the right child scored with the left's sums; a bank named by hand with `count` set to 8; the rows
  left reordered after a refusal; the missing direction ignored in the scoring test. S7b: the rolled product not
  restarted at the first tree; zero-weight rows counted; precision-weighted rows counted w times; the old leaf table
  used for the inverse; the variance leaf map not rebuilt at `setState`; the rollback leaving the table at the
  proposal; `setData` rescattering from a stale table. S7c: arm 3 chosen for logistic (weights that change); `t * sqrt(t)` written as
  `sqrt(t)`.
- **Stacks on:** S2 (the row test), S4 (variance replay), S3 and S9 (moves.hpp and model.hpp hunks land first).
- **Board:** finishes 31's arm 2 and arm 3; arm 5's pow half; reshapes or closes 58. The chain split (dec-B764) then
  builds its shared forest base on the map storage. **Hours:** S7a 5 to 7 (the standing check), S7b 18 to 24 (the
  table and its four paths, the count vector, the pins), S7c 2 to 3 and 1 for C22's timing, the re-record and exact
  gates 2 to 3 (S7d about 6 more if it joins); 28 to 38 in all (critique 35 to 50: S7b alone 20 to 30, the re-record
  and z-runs 4 to 6).

### S1a. Survival with a sparse matrix; multinomial with subset

- **The change:** [`directResponse`](../../R/dbarts.R) admits a dgCMatrix for aft and hazard; multinomial accepts
  `subset` (counts, factor, offset matrix and weights subset together; the test rows are left whole, as a gaussian
  `bart(subset = 1:50, test = <7 rows>)` keeps its 7 test rows, run on main); multinomial's refusal of
  monotone and variance says what is refused in plain words (dec-B920) instead of how the code is built.
- **Tier:** R surface. **Draws:** none. **Gates:** the touched test files, the snapshots, lint, air, doc-freshness,
  codoc. **Board:** closes survival-sparse-matrix (43.2) and multinomial-subset (43.3). **Hours:** 2 to 3
  (critique 6 to 9 with S1b).

### S10. R per-call costs

Arm 7, with outer-loop-call-overhead (Order 45): the first interrupt check of a run skipped when the last was under
50 ms ago, inside [`userInterrupted`](../../src/R_interface_bartcore.cpp) and off while a test fakes an interrupt;
the sampler's environment read directly inside its methods; [`controlMovesReadByNoForest`](../../R/forestDoor.R)'s
default control built once. Gates: test-monotone.R and test-capi.R (whose first form failed), then the R-surface
battery. `setModel`, `setTestPredictor`, one-row `predict`, `setPredictor` and `storeState` stay open on 45.

## The checks that catch the next case (S11)

Gate-only slices, reviewed at the R-surface tier.

**S11a, landing B, before any slice it gates: bench-cells.R.**

- benchmarks/R/bench-cells.R: `Rscript bench-cells.R compare <libA> <libB> [cells=...] [rows=...] [trees=...]
  [rounds=...]`. Cells: numeric, missing5-right, missing5-left, factor10, factor80, sparse5, weighted, probit,
  logistic, ordinal, nbinom, multinomial, variance (1 + 40, 75 + 40, 200 + 40), linear1, linear3, test (n.test = n),
  predict, single. Each process runs one library and one cell (warm-up sweeps, then timed blocks, the median of the
  blocks); arms alternate by round; data seeds vary by round and match across arms. It prints ms a sweep, each
  cell's ratio to the numeric cell of the same library, the B/A ratio of each round and the interval over the paired
  rounds that the bench rule reads, and a hash of the fitted values. It needs nothing from S0 but the `single` cell,
  which it skips on a library without single storage.

**S11b, landing C: the source check, the cell test and the refusal reasons.**

- tools/check-engine-shapes.R, run by lint.yaml: (1) `is_same_v<ResidT` in src/bartcore only on a line holding
  `static_assert`; (2) `columnIsSparse(` and `sparseColumn(` in src/bartcore only in data.hpp and rowtest.hpp, and
  from S4 on, which extends the rule, no `codes() != nullptr` storage choice outside them (predict's own goes in S4);
  (3) no `#include` of a `.c` file anywhere under src/; (4) written against the tree S8 leaves: no
  `<immintrin.h>`, `<arm_neon.h>`, `<misc/intrinsic.h>`, `_mm` name or NEON vector name (`vld1q_`, `vaddq_`,
  `float64x2`) in src/bartcore; in src/misc, those only in simd.c (its cpuid probe) and linearAlgebra_neon.c if C7's
  timing keeps it. S8 drops `<misc/intrinsic.h>` from the add files that use nothing from it (linearAlgebra_avx.c is
  a plain unrolled loop). Like tools/check-lint-rule.R, it plants each violation in a temporary copy and fails if any
  planted case passes.
- A compile flag, `BARTCORE_PATH_COUNTERS`, set only by tests/cpp's cell target, turns `BARTCORE_COUNT_PATH(p)` into
  an increment of a per-path counter; in every other build it is empty. Paths: block partition, plain partition,
  score in place, score by reordering, combined pass, two passes, block routing, row-at-a-time routing, block
  replay, flat replay a row at a time, test map gathered, test map rebuilt.
- tests/cpp/test_cells.cpp, 10 sweeps of 5 trees at 300 rows a cell. The base grid is every cell of (dense, sparse)
  x (cut, missing left, missing right, factor of at most 63 levels, pooled factor) x (weighted, not) x (double,
  single) x (mean forest, with a variance forest) x (no test rows, test rows), 160 cells. Each further axis is
  crossed with the row-test axes (storage x rule, 10 cells) for each of its other values: model kind (several
  forests, multinomial), leaf kind (monotone, linear, gp), factory (`createSamplerOverStore` beside
  `createSampler`, the several-forest and multinomial factories coming with model kind), predict (kept trees, live
  trees), uneven cut counts; about 100 cells more. It asserts that no fallback path counted except in a listed cell,
  each listed with its reason as a plain constraint. Cells refused at creation are counted as refused and skipped;
  their words are pinned by composition-matrix.R, not here. The list at landing C: sparse takes the plain partition
  (blocks measured slower on x86 while the rank read calls a library popcount); variance trees score by reordering
  (until S7); test rows and predict route a row at a time (until S4). From landing E, a cell with test rows also asserts that
  the test map was gathered and that it was rebuilt for fewer trees than the sweeps' trees in all (a rebuild of every
  tree every sweep is the fallback). S4 and S7 each shrink the list in their own landing;
  S5 and S6 turn refused cells into running ones. Of dec-B985's eight gaps, the grid reaches 1 (rule), 3 (model kind
  with test rows), 4 (predict, live), 5 (model kind with sparse), 6 (factory with single) and 7 (uneven cuts); 2 and
  8 are R-side and are composition-matrix.R's cells.
- What the counters cannot see: they report an existing fallback being taken. A new copy written apart, with no
  counter, is seen only by the source check's rules and the review questions below; nothing catches it mechanically
  in general.
- Refusal reasons: each refused cell of docs/design/feature-matrix.md carries its reason (a ruling may be cited
  there), and benchmarks/R/composition-matrix.R fails on a refused cell with no reason (C13). It runs at landing C
  and at each landing that lifts or adds a refusal (F, H, S1a).

**S11c, landing I: the cost table and the review questions.**

- benchmarks/cell-costs.sh runs bench-cells.R's cells under `valgrind --tool=callgrind` (Linux, in the container job)
  with collection on the sweep alone, and writes instructions a row a tree a cell; benchmarks/baselines/cell-costs-<sha>.csv
  holds each cell's ratio to numeric, an expected bound and, above 1.3, the reason. The script fails on a cell above
  its bound or above 1.3 without a reason. It is a weekly alarm in the valgrind workflow, not a landing gate: the
  bench rule gates each landing, and catches the 4 to 30 percent items below 1.3 that the table is not meant to.
  Its bounds start from today's ratios, so it sees drift, not slowness that exists today; the 1.3 rule and its
  reasons are what face today's. bench-cells.R's time ratios cover the memory-bound cells callgrind misjudges.
- Three questions join the Reviewer checklist of docs/plans/README.md: "Which cases does this fast path refuse, and
  what was measured for each?"; "For which other type, leaf, storage, weight or kind of tree does this loop exist?
  Name the copy and why it is one, or use it."; "Is any count, width or bank number written by hand where a constant
  exists?"

- **Mutants (all three):** each planted pattern of the source check (a NEON name and `<misc/intrinsic.h>` in
  src/bartcore among them); a fallback forced for missing-left (the cell test must fail); a linear-leaf cell routed
  a row at a time after S4 (it must fail); a new row-test type added to `withRowTest` (it must appear in the
  permutation test's count); a refused cell's reason removed from feature-matrix.md (composition-matrix.R must
  fail); a cell's bound lowered below its measured ratio (cell-costs.sh must fail).
- **Hours:** S11a 4 to 6, S11b 5 to 7 (critique 12 to 20 for both, with the added axes), S11c 3 to 4 (critique 4 to
  6: callgrind toggles in a container job, bounds with reasons).

## The latent-draw audit

D3 (dec-B989). Neither lens of the abstraction audit read closely the step that draws the latent values of probit,
logistic, multinomial, ordinal and negative binomial fits, which approximate-draws-s3 rewrites (three new engine
files, pgdraw.hpp, pgrows.hpp and pgstep.hpp, about 1,170 lines).

- **When:** once approximate-draws-s3 is on main, at any point in the landing order, before 1.0-0. It is reading
  and prototypes, not a landing, so the engine queue does not stop for it; its timed prototypes are not run while a
  landing's bench runs.
- **What:** two independent readers, as the tree code had: one for design and abstraction, one for speed on the
  machine, each with timed prototypes (x86 and arm64), over the latent-draw loops as main then has them. They take
  as given what this plan already changes there (S12's pnorm, S7c's A9, S9's arm 6) and the design lens's one
  latent finding (five loops that write the same membership by hand), and say whether the rewrite already gives
  those five one shared write.
- **Its outcome:** the findings go to the maintainer, not the board. This plan waits on nothing from it unless a
  finding is ruled in; then C27 places it (a neutral finding a landing of its own, a draw-moving one into S7 if ruled
  before S7's timings start).
- **Cost:** under 10 agent hours (dec-B989's figure), outside [Totals](#totals).

## After 1.0-0

- Forest settings shared across forest kinds (W2) as the first half of dec-B764's shared base; then one forest type
  for both kinds, retiring the variance forest's twinned functions in chain.hpp.
- dec-B763, then dec-B767; S4 and S6 have cleared their way.
- A monotone constraint on xbart's folds, if wanted (S6: no R door builds one today).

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

Each slice's hours as this plan estimates them after the revision, beside the critique's; the larger is used for
the order and the budget.

| slice | tier | plan | critique | used |
|---|---|---|---|---|
| S11a | gate-only | 4-6 | 12-20 for S11a and S11b | 5-8 |
| S2 | engine | 7-9 | 10-16 | 10-16 |
| S8 | engine | 4-8 | 5-10 | 5-10 |
| S11b | gate-only | 5-7 | (with S11a) | 8-12 |
| S12 | engine | 3-5 | 4-8 | 4-8 |
| S3 | engine | 4-5 | 4-6 | 4-6 |
| S9 | engine | 4-6 | 6-10 | 6-10 |
| S4 | engine | 12-15 | 14-20 | 14-20 |
| S4b test-row leaf map | engine | 9-12 | - | 9-12 |
| F5's four sites (in S4b) | engine | 1-2 | - | 1-2 |
| thread cutoffs (end of S4) | engine | 2-3 | - | 2-3 |
| S5 | engine, R surface | 10-13 (with dec-B988's switch) | 9-14 | 10-14 |
| S1b | R surface | 2-3 | 6-9 for S1a and S1b | 3-4 |
| S6 | engine | 12-16 | 15-25 | 15-25 |
| S7 (a to c; d about 6 more if it joins) | engine, shifting | 28-38 | 35-50 | 35-50 |
| S11c | gate-only | 3-4 | 4-6 | 4-6 |
| S1a | R surface | 2-3 | (with S1b) | 3-5 |
| total | | 112-155 | 124-194 | 138-211 |
| reviews | | about 26 | 30-40 | 31-42 |

Reviews: one engine review a landing (C, D, E, F, H, I) at 3 to 5 hours with its fix round, E's 1 to 2 more for
S4b's state and setters, and sonnet reviews for B, S1a and S1b. The critique's column predates S4b and F5 (C26);
the latent-draw audit is outside these totals. S0's review and timing are its own plan's; S10 is counted under Order 45; waiting for the x86 box's
lock is not counted.
