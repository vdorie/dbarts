#ifndef BARTCORE_PATHS_HPP
#define BARTCORE_PATHS_HPP

/// \file
/// Counts of the ways the sweeps of a chain went, where there is a quick way
/// and a slower one with the same values, so that a program can ask of each
/// composition which it takes. Only a program built with
/// BARTCORE_PATH_COUNTERS, all of it, counts anything: elsewhere
/// BARTCORE_COUNT_PATH is empty and evaluates nothing.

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
  /// A split into two leaves, a birth's or a new rule's, scored where its rows
  /// lie.
  splitInPlace,
  /// The same scored once its rows were moved.
  splitByMoving,
  /// A new rule above another split scored once its rows were moved.
  branchByMoving,
  /// The test fits of a forest formed from the map of its test rows' leaves.
  testFitsGathered,
  /// The test rows routed through one tree to bring that map up to date.
  testTreeRouted,
  /// One row taken down a tree by itself.
  rowRoutedAlone,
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
