#ifndef MISC_LEAF_LOOPS_H
#define MISC_LEAF_LOOPS_H

#include <stdbool.h>
#include <stdint.h>

#include <misc/stddef.h>

/// \file
/// The loops of a tree's sweep over its rows, eight or more rows at a time, for the processors that
/// have the instructions. Which leaf a row is in is its node's number, held in one byte.
///
/// Each loop gives what the plain loop over the same rows does, to the bit. A leaf's sum is spread over
/// several that are added together later: the sums of leaf k begin at sums[k * S], and the row
/// numbered i in the call adds to number i % S of them, S being MISC_LEAF_LOOP_FLOAT_SUMS where what is
/// summed is held in float and MISC_LEAF_LOOP_DOUBLE_SUMS where it is held in double. The rows of other
/// leaves may add 0 to a sum, which changes none but one of -0: the sums a caller begins are to be 0.
///
/// A weighted row adds w * z, rounded once where the compiler may use fused multiply-adds (__FMA__) and
/// twice where it may not.

#ifdef __cplusplus
extern "C" {
#endif

/// The most leaves any of the loops takes.
#define MISC_LEAF_LOOP_LEAVES 16

/// One past the largest node that mergeNodes merges or that is a leaf of a tree a pass takes. The other
/// loops take any node a byte holds.
#define MISC_LEAF_LOOP_NODES 32

/// How many sums a leaf's rows are spread over, where what is summed is held in float and in double.
#define MISC_LEAF_LOOP_FLOAT_SUMS 8
#define MISC_LEAF_LOOP_DOUBLE_SUMS 4

/// The trees a pass takes: the most leaves of the one it goes to, and one past the largest node that is a
/// leaf of either. The plain loop is as quick past them.
typedef struct {
  misc_size_t numLeaves, numNodes;
} misc_leafLoopLimits;

/// The leaves of a tree, as their nodes, and the value of each node that is one.
typedef struct {
  const uint8_t* leaves;
  misc_size_t numLeaves;
  const double* values;
} misc_leafValues;

/// The loops of one instruction set: two that say which node each row comes to, two that sum the rows of
/// some leaves, and the pass from one tree to the next, with the trees it takes.
typedef struct {
  /// Makes \p node of each of \p nodeOf that \p isMerged holds 255 for, and writes the others as they
  /// are. isMerged has 0 or 255 for each of MISC_LEAF_LOOP_NODES nodes, and one past them is not
  /// merged. \p out may be \p nodeOf.
  void (*mergeNodes)(const uint8_t* nodeOf, misc_size_t length, const uint8_t* isMerged, uint8_t node,
                     uint8_t* out);

  /// Sends the rows that are in \p node to \p leftChild, or to the node after it if their code is
  /// above \p cut. The largest code is a missing one and goes left where \p missingGoesLeft. Returns
  /// how many went right.
  misc_size_t (*splitNode)(uint8_t* restrict nodeOf, const uint16_t* restrict codes, misc_size_t length,
                           uint8_t node, uint16_t cut, bool missingGoesLeft, uint8_t leftChild);

  /// Adds the rows of each of \p numLeaves leaves, MISC_LEAF_LOOP_LEAVES at most, to its sums of z; or,
  /// where \p w is not null, to those of w z and of w.
  void (*sumFloat)(const float* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                   misc_size_t length, const uint8_t* restrict leaves, misc_size_t numLeaves,
                   double* restrict sums, double* restrict weightSums);
  void (*sumDouble)(const double* restrict z, const double* restrict w, const uint8_t* restrict leafOf,
                    misc_size_t length, const uint8_t* restrict leaves, misc_size_t numLeaves,
                    double* restrict sums, double* restrict weightSums);

  /// Adds to each row of \p resid the value of its leaf in \p fit less that of its leaf in
  /// \p previousFit, both rounded to float first, and then the row to the sums of its leaf in fit: of
  /// resid, or where \p w is not null of w times it, and where \p weightSums is not null of w. Either
  /// tree has MISC_LEAF_LOOP_LEAVES leaves at most and every row in one of them.
  void (*rollFloat)(float* restrict resid, const float* restrict w, const uint8_t* restrict leafOf,
                    const uint8_t* restrict previousLeafOf, misc_size_t length, const misc_leafValues* fit,
                    const misc_leafValues* previousFit, float* restrict sums, float* restrict weightSums);
  misc_leafLoopLimits rollFloatLimits;
  /// The same in double.
  void (*rollDouble)(double* restrict resid, const double* restrict w, const uint8_t* restrict leafOf,
                     const uint8_t* restrict previousLeafOf, misc_size_t length, const misc_leafValues* fit,
                     const misc_leafValues* previousFit, double* restrict sums, double* restrict weightSums);
  misc_leafLoopLimits rollDoubleLimits;
} misc_leafLoopTable;

/// The loops of the instruction set in force (misc_simd_setSIMDInstructionSet), null where it has none.
extern const misc_leafLoopTable* misc_leafLoops;

#ifdef __cplusplus
}
#endif

#endif // MISC_LEAF_LOOPS_H
