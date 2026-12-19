#ifndef SPEC_INTERNAL_H
#define SPEC_INTERNAL_H

// What a sampler's creation is told beyond dbarts_sampler_spec: structs of
// plain C, laid out as dbarts.h would ship them, each read as that header reads
// an appended field, so one whose bytes are all zero states nothing. Everything
// here is borrowed for the creation alone, a multinomial response aside.

#include <cstddef> // size_t
#include <cstdint> // int32_t, int8_t, uint8_t

#include <dbarts/dbarts.h> // dbarts_leaf_model

#include "bartcore/data.hpp" // ColumnStore, SuppliedCutGrid

namespace bartcore_bridge {

/// How one forest proposes: its mixture, which states all six of its
/// probabilities, the perturb window in grid positions, and its level step.
/// Always handed by pointer, null where none is stated, since an all-zero
/// mixture is a forest whose structure is frozen.
struct ForestMoves {
  double birthOrDeath, swap, change, perturb, ruleGibbs;
  double birth; ///< of a birth or death, the probability of a birth
  std::int32_t perturbWidth;
  int levelGibbs; ///< a LevelGibbs value
};

/// When a forest takes the exact Gibbs step on its trees' levels.
enum LevelGibbs {
  LEVEL_GIBBS_AUTOMATIC = 0, ///< where the forest's structure is frozen
  LEVEL_GIBBS_ALWAYS = 1,
  LEVEL_GIBBS_NEVER = 2
};

/// Which columns may share a root-to-leaf path: at most maxOrder distinct ones,
/// 0 for any number, and no forbidden pair, two column indices a pair.
struct InteractionRecord {
  std::size_t maxOrder;
  const std::size_t* forbiddenPairs;
  std::size_t numForbiddenPairs;
};

/// The partition of a forest's trees over blocks of columns: block g's trees,
/// treeCounts[g] of them, split on its own columns alone. blockOfColumn holds
/// a block per predictor, negative for none.
struct BlockRecord {
  std::size_t numBlocks;
  const std::int32_t* blockOfColumn;
  const std::size_t* treeCounts;
};

/// The leaves of THE forest. model names one of dbarts_leaf_model's:
/// LINEAR and GP read covariates, GP the two below them, and a direction per
/// predictor in {-1, 0, 1} goes with MONOTONE leaves.
struct LeafRecord {
  int model;
  const std::size_t* covariates;
  std::size_t numCovariates;
  const double* lengthscales; ///< one a covariate, null to take them from x
  std::size_t maxLeafSize;    ///< past it a gp leaf is constant; 0 for 256
  const std::int8_t* monotoneDirections;
  int monotoneIsJoint; ///< condition the trees and the leaves together
};

/// The variance forest, with no trees for none.
struct VarianceRecord {
  std::size_t numTrees;
  double base, power;
  const std::size_t* columns;
  std::size_t numColumns;
  const ForestMoves* moves;
};

/// What one forest of several multiplies.
enum ForestRecordKind {
  FOREST_KIND_NONE = 0,
  FOREST_KIND_LEVELS = 1, ///< a factor, a 0/1 column a level
  FOREST_KIND_NUMERIC = 2
};

/// One forest of several. Its size is sd, in the response's units, or
/// sdMultiple of the response's scale, 0 for neither; amplitudeDf is its
/// coefficient's Student-t prior's, +Inf for a normal one and 0 for none
/// stated. basis holds numBasisColumns values a row, column-major.
struct ForestRecord {
  std::size_t numTrees;
  double base, power;
  double sd, sdMultiple;
  int updateAmplitude;
  double amplitudeDf;
  const std::size_t* columns;
  std::size_t numColumns;
  int kind; ///< a ForestRecordKind
  const double* basis;
  std::size_t numBasisColumns;
  InteractionRecord interactions;
  BlockRecord blocks;
  const ForestMoves* moves;
};

/// A multinomial response over the spec's numCategories: n x K counts and an
/// n x K offset, both category-major, and each row's total. The sampler
/// borrows them for its life, so they are the caller's to keep.
struct MultinomialRecord {
  const int* counts;
  const int* trials;
  const double* categoryOffset;     ///< null for none
  const double* categoryTestOffset; ///< one row a test row; null for none
};

/// What a caller that knows the store's two dense blocks says of a source:
/// per column, k >= 0 for column k of denseValues and k < 0 for column ~k of
/// denseCodes, and how many columns denseValues holds. Without it a source's
/// own rule decides, by kind.
struct DenseSplit {
  const std::int32_t* channels;
  std::size_t numDenseColumns;
};

/// What a sampler made again from a record takes in place of deriving it, so
/// that it is the sampler the record was kept of.
struct RecreationRecord {
  const std::uint8_t* missingSeen; ///< p: which columns have held a missing value
  bartcore::SuppliedCutGrid cutGrid;
  bartcore::SuppliedStandardization standardization;
  /// Of several forests, the response's scale and units, 0 for none.
  double forestAnchor, forestUnit;
  /// Per forest, 0 for none: a numeric basis's scale, and a forest's part of a
  /// prior total that several share.
  const double* basisScales;
  const double* forestShares;
};

/// What a creation states beside its dbarts_sampler_spec. All zero, it adds
/// nothing.
struct SpecExtension {
  /* in the shape the header would append */
  LeafRecord leaf;
  /// THE forest's bounds, or every category's: the columns it may split on,
  /// null for every one, and how they may meet.
  const std::size_t* columns;
  std::size_t numColumns;
  InteractionRecord interactions;
  BlockRecord blocks;
  const ForestMoves* moves; ///< every forest's that states none of its own
  const ForestMoves* forestMoves; ///< THE forest's own, or every category's
  int skipsRescale; ///< never rescale the trees and a drawn k together
  VarianceRecord variance;
  std::size_t numForests; ///< 0 for the one the spec's fields describe
  const ForestRecord* forests;
  MultinomialRecord multinomial; ///< read under DBARTS_FAMILY_MULTINOMIAL

  /* what no caller in C states */
  DenseSplit xSplit, xTestSplit;
  RecreationRecord recreation;
  /// A built store in x's place, moved from: a subset of a data handle's rows,
  /// whose test rows it holds.
  bartcore::ColumnStore* store;
  /// The 0/1 active-row mask the caller installs on the built sampler, read
  /// here for the rows a scale is taken over.
  const double* activeRows;
  /// Fewer than two of the caller's units, each of many rows, are in.
  int tooFewUnitsIn;
};

} // namespace bartcore_bridge

#endif // SPEC_INTERNAL_H
