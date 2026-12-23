# Kernel vocabulary

The contract between the generic BART core and the compiled kernel library
(`misc.a`). Everything the sampler does per observation must be expressible
as calls into this vocabulary; the generic layer only decides which kernel to
run on which column over which index set, a decision made once per node
operation. This document is normative for the generalized core: adding or
changing a kernel requires updating it and running benchmarks/kernels. For
where the engine calls into this vocabulary, see docs/architecture.md.

## Dispatch mechanism

- SIMD variants live in separate translation units compiled with per-ISA
  flags (src/misc/Makefile); the dispatched entry points are function
  pointers (e.g. `misc_addVectorsInPlace`) installed by `misc_simd_init()` at
  library load (src/misc/simd.c, called from `R_init_dbarts`).
- `misc_simd_setSIMDInstructionSet(i)` reinstalls pointers for a given level
  (not thread safe; benchmarking/testing use only).
  `misc_simd_getMaxSIMDInstructionSet()` reports the host's ceiling.
- Every kernel handles unaligned input; there is no aligned-only variant and
  no alignment contract for callers to satisfy.

## Types

- `misc_xint_t` (misc/types.h): predictor code type, fixed to `uint16_t` by
  `configure.ac`'s `AC_DEFINE_UNQUOTED(XINT_TYPE, uint16_t, ...)` - there is
  no configure switch to change it. No kernel takes it.
- `misc_size_t` (misc/stddef.h): `size_t`; lengths and counts.
- `misc_index_t` (misc/stddef.h): `uint32_t`; the per-observation gather
  index every indexed kernel takes, narrowed from `size_t` to halve the hot
  index buffers. Matches the engine's `index_t`.

## Current vocabulary

### Partition (engine-side, src/bartcore/rowtest.hpp)

Not a misc.a kernel. A row test is an object that says which side of a split a
row goes to, one a kind of rule over either storage of a column's codes
([`RowTests`](../../src/bartcore/rowtest.hpp) lists them), and one loop,
compiled for each, moves the rows
([`partitionRows`](../../src/bartcore/rowtest.hpp)).
[`Tree::withRowTest`](../../src/bartcore/tree.hpp) picks the test of a rule.

- Returns the number of rows on the left; on exit `rows[0 .. left)` are left
  rows, the rest right. The rows are any index set, permuted in place.
- **Unstable**: the k-th misplaced row from the left changes places with the
  k-th from the right. The one candidate consumer of a stable variant (sparse
  columns) was prototyped and rejected in favor of a rank-bitmap layout that
  keeps this contract (docs/design/sparse-columns.md). The pairing is part of
  the draws, since a leaf is summed in the order its rows lie in.
- A dense column is read a block at a time, its misplaced rows noted without a
  branch; a rank-stored one takes the plain two-pointer loop. Portable C++, with
  no instruction-set variant.

Flat-descent sibling (engine-side, src/bartcore/tree.hpp): the saved-tree
replay partitions rows over a flattened node rather than a store column, so
it reads cells from whichever channel a borrowed predictor source holds them
in. partitionFlatIndicesOver ([`partitionFlatIndicesOver`](../../src/bartcore/tree.hpp)) is templated over a Cells
policy - DoubleCells ([`DoubleCells`](../../src/bartcore/tree.hpp)) over the double channel, CodeCells ([`CodeCells`](../../src/bartcore/tree.hpp)) over
int32 level codes, whose ordinal cut is the largest code the threshold
admits (codeThresholdBelow, [`codeThresholdBelow`](../../src/bartcore/data.hpp)) - and partitionFlatIndices
([`partitionFlatIndices`](../../src/bartcore/tree.hpp)) picks the channel ONCE per node from the column reader's
codes(), whose three arms are dense values, dense codes, and a CSC-backed
column's rank lookup ([`PredictorSourceColumnReader::codes`](../../src/bartcore/data.hpp)). A coded column pays one 4-byte load
per row and no per-row conversion.

### Sufficient statistics / moments (misc/stats.h, src/misc/moments.c)

Family: mean, variance (given or computing mean), sum of squared residuals;
each crossed with {full-vector, indexed} x {unweighted, weighted}:

    misc_compute[Indexed][Weighted]Mean
    misc_compute[Indexed][Weighted]VarianceForKnownMean
    misc_computeVariance / misc_computeIndexedVariance
    misc_compute[Weighted]SumOfSquaredResiduals

Weighted mean returns w'x / w'1 and reports w'1 (the effective count) through
an out-parameter; variance is ssr / (n - 1). These compute exactly the
constant-leaf sufficient statistic (sum w, sum wz, sum wz^2 in normalized
form); the generalized `LeafModel::accumulate` for the constant leaf is a
thin wrapper over them.

Threaded variants: `misc_mt_*` (flat thread manager) and `misc_htm_*`
(hierarchical thread manager, taskId-scoped so per-chain tasks can subdivide;
misc/thread.h). Single-thread, mt, and htm variants must agree numerically
apart from reduction order.

IMPORTANT: the serial fast path is the `misc_compute*Fast` family: the
unrolled accumulators without the thread-manager indirection. bartcore calls
them directly; the htm entry points delegate to them when run without a
manager (or single-threaded). The plain `misc_compute*` moment functions
dispatch to slower online algorithms at different cutoffs and remain only
for standalone callers.

### Vector operations (misc/linearAlgebra.h)

Backfitting state maintenance (`totalFits` updates), all over `double`:

- axpy family: `misc_subtractVectors`, plus the in-place
  `misc_addVectorsInPlace[WithMultiplier]` and
  `misc_subtractVectorsInPlace` (dispatched pointers).
- scalar ops: `misc_addScalarToVectorInPlace`, `misc_setVectorToConstant`,
  `misc_setIndexedVectorToConstant`, scalar multiply.
- elementwise: `misc_hadamardMultiplyVectors[InPlace]`.
- reductions: `misc_sumVectorElements`, `misc_sumIndexedVectorElements`.
- layout: `misc_multiplyMatrixIntoVector`.

### Support (not hot-path)

Adaptive radix tree (misc/adaptiveRadixTree.h), binary IO, string utilities,
thread managers themselves. Not part of the per-observation contract.

`misc_logGamma` (misc/stats.h, src/misc/logGamma.c) is the engine's one
log-gamma: the C library's own value, bit for bit, through its reentrant
form, since `lgamma` writes the process-wide `signgam` and chains on worker
threads would race on it. The Student-t log-likelihood takes it through the
engine's own t density (`misc::StudentTLogDensity`, misc/studentT.hpp), not
R's `dt`, which reaches `lgamma`.

## Planned additions (generalized core)

Each lands with a scalar reference implementation first (same table slot),
SIMD specializations only when profiling justifies them.

1. **Width variants**: scan kernels for u8 codes alongside u16, where
   profitable; a u8 partition is another codes object under the row tests.
2. **Categorical membership partition**: LANDED engine-side, as the row tests
   [`InCategories`](../../src/bartcore/rowtest.hpp) and
   [`InPooledCategories`](../../src/bartcore/rowtest.hpp).
3. **NA-aware variants**: LANDED engine-side: a missing row goes right under
   the plain test and left under
   [`AboveCutMissingLeft`](../../src/bartcore/rowtest.hpp). See
   docs/design/mia-missingness.md.
4. **Sparse partition**: LANDED engine-side: each row test over
   [`RankedCodes`](../../src/bartcore/rowtest.hpp).
5. **Cut-scan histogram**: LANDED 2026-07-10, but not as a misc.a kernel -
   the cut-scan is header-only in bartcore (src/bartcore/scan.hpp
   `scanOrdinalCuts` + src/bartcore/grow.hpp `growTreeFromRoot`), leaf-model
   templated rather than a fixed-suffstat entry point in this vocabulary.
   See docs/design/grow-from-root.md.
6. **Fused suffstat updates** as profiling demands (e.g. weighted count+sum
   in one pass for Polya-Gamma iterations).

## Invariants

- No kernel allocates, throws, or calls back into generic code.
- Index arrays are `misc_index_t`; kernels never reorder anything but their
  own `indices` argument.
- Reduction order may differ between thread counts. The only dispatched
  kernels are elementwise passes, and no draw-path
  reduction is dispatched, so a fit is BITWISE identical across the
  instruction sets one host dispatches over (inst/tinytest/test-simd.R
  gates it) wherever multiply-adds fuse within one expression or not at
  all; a GCC build for an FMA target does not promise it (the
  Reproducibility contract in docs/architecture.md). Cross-host agreement
  is statistical only.
- Instruction-set switching is a test/bench facility only; production
  installs once at load.
- misc.a is R-free and prints nothing; standalone consumers need no stubs.
