# Kernel vocabulary

The loops over rows that the engine runs, and which of them are kernels of the
C library `misc.a`: elementwise passes over vectors of doubles, two sums of
squares, a log-gamma and, where the processor has AVX2, loops that take a tree's
rows many at a time. Everywhere else, and for the trees and rules those leave,
the rows of a tree are parted and summed by loops of the engine's own, compiled
for each kind of rule and leaf. Adding or changing a
kernel requires updating this document and running benchmarks/kernels. For
where the engine calls them, see docs/architecture.md.

## Dispatch mechanism

- Five elementwise passes are function pointers (e.g. `misc_addVectorsInPlace`),
  installed by `misc_simd_init()` at library load (src/misc/simd.c, called from
  `R_init_dbarts`): the plain C loops of src/misc/linearAlgebra.c, or those of
  linearAlgebra_avx.c on x86 with AVX and of linearAlgebra_neon.c on arm64,
  each file compiled with its own flags (src/misc/Makefile). The plain loops
  are compiled for SSE2 on x86-64 already, so there is no file for it.
- The loops over a tree's rows are one table,
  `misc_leafLoops` (misc/leafLoops.h), null where the processor has none: the
  engine's own loops are what runs then. The reference build never takes them.
- `misc_simd_setSIMDInstructionSet(i)` reinstalls pointers for a given level
  (not thread safe; benchmarking/testing use only).
  `misc_simd_getMaxSIMDInstructionSet()` reports the host's ceiling.
- Every kernel handles unaligned input; there is no aligned-only variant and
  no alignment contract for callers to satisfy.

## Types

- `misc_size_t` (misc/stddef.h): `size_t`; lengths and counts.
- `misc_index_t` (misc/stddef.h): `uint32_t`; the per-observation gather
  index every indexed kernel takes, narrowed from `size_t` to halve the hot
  index buffers. Matches the engine's `index_t`.

No kernel takes a predictor's codes: their type, `xint_t`, is the engine's
([`xint_t`](../../src/bartcore/data.hpp)).

## Current vocabulary

### Partition (engine-side, src/bartcore/rowtest.hpp)

Not a misc.a kernel. A row test is an object that says which side of a split a
row goes to, one a kind of rule over either storage of a column's codes
([`RowTests`](../../src/bartcore/rowtest.hpp) lists them), and one loop,
compiled for each, moves the rows
([`partitionRows`](../../src/bartcore/rowtest.hpp)).
[`Tree::withRowTest`](../../src/bartcore/tree.hpp) picks the test of a rule.

- Returns the number of rows on the left; on exit `rows[0 .. left)` are left
  rows, the rest right, both in the order they were given: rows that ascend
  still do on each side. The caller lends a buffer as long as the rows.
- The order is part of the draws, since row i of the data goes to sum i mod W
  of its leaf ([`NodeSums`](../../src/bartcore/rowpass.hpp)) and each sum adds
  its rows in the order they lie in.
- One loop without a branch on the test, for a dense column and a rank-stored
  one alike. Portable C++, with no instruction-set variant.

Flat-descent sibling (engine-side, src/bartcore/tree.hpp): the saved-tree
replay partitions rows over a flattened node rather than a store column, so
it reads cells from whichever channel a borrowed predictor source holds them
in. The loop is the same partitionRows, over row tests of its own
([`FlatAboveCut`](../../src/bartcore/rowtest.hpp), [`FlatInCategories`](../../src/bartcore/rowtest.hpp),
[`FlatInPooledCategories`](../../src/bartcore/rowtest.hpp)), each taking the cells as a type:
[`DoubleCells`](../../src/bartcore/rowtest.hpp) over doubles, dense or by rank, and
[`CodeCells`](../../src/bartcore/rowtest.hpp) over int32 level codes, whose ordinal cut is the
largest code the threshold admits ([`codeThresholdBelow`](../../src/bartcore/data.hpp)).
[`withFlatRowTest`](../../src/bartcore/tree.hpp) picks the test ONCE per node, and
[`withColumnCells`](../../src/bartcore/rowtest.hpp) the channel. A coded column pays one 4-byte
load per row and no per-row conversion. Where the rows are settings of the same rows
([`RowSettings`](../../src/bartcore/row_settings.hpp)),
[`routeSettingsBelow`](../../src/bartcore/tree.hpp) parts a list of settings by the same test and
the same partitionRows, asked at each setting's first row.

### Sums over a leaf's rows (engine-side, src/bartcore/rowpass.hpp)

Not a misc.a kernel either: [`NodeSums`](../../src/bartcore/rowpass.hpp) is the
one accumulator of a leaf's statistic, over the leaves of a tree or a few of
them, a type for each statistic and number of sums.

### A tree's rows, many at a time (misc/leafLoops.h, src/misc/leafLoops_avx2.c)

To the bit what the two sections above give, for at most 16 leaves, over a map of
bytes:

- `mergeNodes` and `splitNode`: which node each row comes to. The first puts the
  rows of a branch's old leaves in the branch's own node, by a table of 32 bytes,
  so those leaves' nodes are below 32. The second sends a node's rows, any a byte
  can name, to its children by a cut of one dense column of 16-bit codes. Factors
  and sparse columns take the engine's row tests.
- `sumFloat` and `sumDouble`: the sums of each leaf, weighted or not, 8 or 4
  rows at a time, one to each of the leaf's sums.
- `rollFloat` and `rollDouble`: the pass over every row from one tree to the
  next, which changes the residual by the two trees' leaf values and adds it to
  the leaves' sums. In single precision the leaves of both trees are nodes below
  32. In double it is for trees of at most 6 leaves, all nodes below 16, past
  which the plain loop is as quick. The first tree's pass, which begins from the
  response, is the plain loop's.

[`BranchRoute`](../../src/bartcore/leaf_loops.hpp) hands them a branch's rules
and [`BranchSums`](../../src/bartcore/leaf_loops.hpp) its sums;
[`rollAndSum`](../../src/bartcore/leaf_loops.hpp) makes the pass. A branch's rows
are not listed to score it: all the map's rows go by, which costs the same whatever
share of them the branch holds. One with fewer than 1 in 32 of them is scored by
its own rows instead ([`MappedRows`](../../src/bartcore/tree_rows.hpp)): at
1,000,000 rows that takes 2 percent off a sweep in double, and at 100,000 rows or
fewer it makes no difference.

On Windows gcc cannot align the stack for the registers these spill, so the file
is compiled to moves that need no alignment and left out where the assembler
cannot write them (src/Makevars.win).

### Sums of squares (misc/stats.h, src/misc/moments.c)

`misc_compute[Weighted]SumOfSquaredResiduals`, over every row, for the draw of
sigma and the sum of squares a sampler reports. On the calling thread and not
dispatched.

### Vector operations (misc/linearAlgebra.h)

Backfitting state maintenance (`totalFits` updates), all over `double`:

- axpy family: `misc_subtractVectors`, plus the in-place
  `misc_addVectorsInPlace[WithMultiplier]` and
  `misc_subtractVectorsInPlace` (dispatched pointers).
- scalar ops: `misc_addScalarToVectorInPlace` and `misc_setVectorToConstant`
  (dispatched pointers), `misc_setIndexedVectorToConstant`,
  `misc_scalarMultiplyVectorInPlace`.
- reduction: `misc_sumIndexedVectorElements`.

Tried, and not taken: the plain loops of linearAlgebra.c stepping one element
at a time to a cache line of the vector written, then going by fours, so that
linearAlgebra_neon.c could go. Cycles against the plain loops as they are:

- arm64, clang, M1 Max: 0.99 to 1.06 where that vector starts on 16 bytes and
  0.60 to 0.87 where it does not. At 200 and 1,000 elements that is as quick
  as the NEON loops or quicker, to within 3 percent; on 100,000, setting a
  vector to a constant takes NEON 0.70 and the stepped loop 1.00.
- x86-64, gcc 13 at -O2, Ryzen 7 3700X, the loops a processor without AVX gets,
  at 200 and 1,000 elements from 16 bytes: adding a vector takes 0.82 to 0.84,
  but subtracting one 1.20 to 1.28 and adding a number 1.44 to 1.48. The loops
  by fours are the same instructions, and with both put on 64-byte boundaries
  every ratio is 0.99 to 1.06: it is where the loops fall in the object, which
  no source says.
- Going by eights takes 0.74 to 1.04 there, and 1.7 to 1.9 under clang on arm64
  for all but setting a constant.

### Support (not hot-path)

`misc_vectorIsConstant`, which the bridge asks of a predictor's column.

`misc_logGamma` (misc/stats.h, src/misc/logGamma.c) is the engine's one
log-gamma: the C library's own value, bit for bit, through its reentrant
form, since `lgamma` writes the process-wide `signgam` and chains on worker
threads would race on it. The Student-t log-likelihood takes it through the
engine's own t density (`misc::StudentTLogDensity`, misc/studentT.hpp), not
R's `dt`, which reaches `lgamma`.

## Invariants

- No kernel allocates, throws, or calls back into generic code.
- Index arrays are `misc_index_t`; kernels never reorder anything but their
  own `indices` argument.
- A dispatched kernel is an elementwise pass or adds in the plain loop's order,
  so a fit is BITWISE identical across the
  instruction sets one host dispatches over (inst/tinytest/test-simd.R
  gates it) wherever multiply-adds fuse within one expression or not at
  all; a GCC build for an FMA target does not promise it (the
  Reproducibility contract in docs/architecture.md). Cross-host agreement
  is statistical only.
- Instruction-set switching is a test/bench facility only; production
  installs once at load.
- misc.a is R-free and prints nothing; standalone consumers need no stubs.
