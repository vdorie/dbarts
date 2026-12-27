#ifndef BARTCORE_PATHS_HPP
#define BARTCORE_PATHS_HPP

/// \file
/// Counts of the ways the sweeps of a chain and its predictions went, where
/// there is a quick way and a slower one with the same values, so that a
/// program can ask of each composition which it takes. Only a program built with
/// BARTCORE_PATH_COUNTERS, all of it, counts anything: elsewhere
/// BARTCORE_COUNT_PATH is empty and evaluates nothing.
///
/// A count says which way was gone, not how fast. A loop within a quick way
/// that comes to do the same work more slowly, such as a sum that loses its
/// batches, changes no count: the timings of benchmarks/ are for that.

#ifdef BARTCORE_PATH_COUNTERS

#include <array>
#include <cstddef>

namespace bartcore {

/// The ways counted. A slow one names what makes it slow.
enum class Path : std::size_t {
  /// A tree's leaves summed in the pass that forms its residual.
  leafSumsInRoll,
  /// The rows of each leaf of a tree gone over after that pass.
  leafSumsByLeaf,
  /// The weights of a tree's rows summed by leaf again, where the sums of the
  /// sweep before do not stand.
  leafWeightsSummed,
  /// A covariate leaf's sums, or its kernel, read as they were last formed,
  /// its rows being the same.
  leafRowsKept,
  /// The rows of a linear leaf summed by a loop that reads the number of
  /// covariates at each, there being none compiled for that number.
  covariatesCountedByRow,
  /// A gp leaf that holds a row of weight zero, scored from the kernel of the
  /// others, copied out of the kernel of them all.
  positiveRowsCopied,
  /// A split into two leaves, a birth's or a new rule's, scored where its rows
  /// lie.
  splitInPlace,
  /// A birth scored once its rows were moved. Counted by the leaf model where
  /// a move takes this way and by Tree where the rows are moved.
  birthByMoving,
  /// A new rule above two leaves scored once its rows were moved.
  splitByMoving,
  /// A new rule above another split scored once its rows were moved. Counted by
  /// the leaf model as the way before it is, and by Tree, where the rows are
  /// moved, for either of the two.
  branchByMoving,
  /// The test fits of a forest formed from the map of its test rows' leaves.
  testFitsGathered,
  /// The test rows routed through one tree to bring that map up to date.
  testTreeRouted,
  /// A map of rows' leaves used at four bytes a row and not at one.
  leafMapWide,
  /// The new rows of a prediction that reach one split of a flattened tree,
  /// parted together.
  flatRowsParted,
  /// One cell of a prediction's new rows read by itself, which asks again how
  /// its column is stored.
  flatCellLookedUp,
  /// One row's code looked up by itself, which asks again how its column is
  /// stored. A row test asks once for all the rows of a rule.
  codeLookedUp,
  count
};

/// How often each Path was taken by \p Of: the leaf model of the trees, or the
/// class that goes the way whatever they are. Not atomic, so a program that
/// reads the counts runs its chains on its own thread.
template <typename Of>
inline std::array<std::size_t, static_cast<std::size_t>(Path::count)>
  pathCounts{};

}  // namespace bartcore

#  define BARTCORE_COUNT_PATH(_OF_, _PATH_)                                    \
    (++::bartcore::pathCounts<_OF_>[static_cast<std::size_t>(_PATH_)])
#else
#  define BARTCORE_COUNT_PATH(_OF_, _PATH_) ((void) 0)
#endif

#endif  // BARTCORE_PATHS_HPP
