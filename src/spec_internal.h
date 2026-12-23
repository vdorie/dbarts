#ifndef SPEC_INTERNAL_H
#define SPEC_INTERNAL_H

// What a sampler's creation is told: dbarts_sampler_spec, and beyond it structs
// of plain C, laid out as dbarts.h would ship them, each read as that header
// reads an appended field, so one whose bytes are all zero states nothing.
// Everything here is borrowed for the creation alone, a multinomial response
// aside.

#include <cstddef> // size_t
#include <cstdint> // int32_t, int8_t, uint8_t

#include <dbarts/dbarts.h> // dbarts_family, dbarts_predictor_source

#include "bartcore/data.hpp" // ColumnStore, SuppliedCutGrid

/// How a sampler reads its weights. PRECISION: a weight multiplies the row's
/// precision, the row's variance the residual one over it. FREQUENCY: a weight
/// counts identical observations, the row standing for that many, and 0 leaves
/// it out of the likelihood.
typedef enum {
  DBARTS_WEIGHTS_PRECISION = 1,
  DBARTS_WEIGHTS_FREQUENCY = 2
} dbarts_weights_type;

/// A complete description of a sampler of one forest, every value resolved:
/// the data, the response family, the priors, the run settings and the seeds.
/// The caller MUST set structSize to sizeof(dbarts_sampler_spec) as it
/// compiled it, which DBARTS_SAMPLER_SPEC_INIT does.
///
/// Internal to the library: dbarts.h does not declare it, so nothing outside
/// fills one and no layout is promised yet. It is written in that header's
/// plain C, and under the rules a shipped struct grows by, so that it can be
/// declared there as it stands.
///
/// Nothing here says "the default": the initializer holds dbarts()'s defaults
/// for a gaussian response wherever they are numbers, and a caller writes over
/// what differs. It must give x, y, numThreads if more than one, the seeds and,
/// for a family with a residual scale (GAUSSIAN, STUDENT, AFT), sigmaEstimate,
/// whose default dbarts() takes from a regression of the response. The values
/// dbarts() resolves per family, beside the initializer's:
///   nodeScale  0.5 under GAUSSIAN, STUDENT and AFT; 3 under PROBIT, ORDINAL
///              and NBINOM; pi * sqrt(3) under LOGISTIC
///   kIsDrawn   1 under PROBIT, LOGISTIC and NBINOM, with kPriorDf 1.5 and
///              kPriorScale 2, k then the starting value; 0 elsewhere
///   weightsType  FREQUENCY under LOGISTIC, NBINOM, PROBIT and ORDINAL
///
/// The struct grows by appending fields, under these rules.
/// - Zero means absent: an appended field whose bytes are all zero (0, NULL)
///   leaves the sampler the one a library without the field builds, and the
///   initializer zeroes what it does not set.
/// - The library reads structSize bytes and takes every field past them as
///   zero, so a description compiled against an older header means what it
///   meant.
/// - A description larger than the library's own is accepted only where every
///   byte past the library's is zero, and is refused (DBARTS_UNSUPPORTED,
///   naming the first such byte) otherwise: a newer caller that asks for
///   nothing new runs on an older library, and one that asks for something new
///   is told.
/// - numTrees, base and power describe the one forest. A later description of
///   several forests states each forest's own, and these are then not read;
///   the leaf prior's fields keep one meaning, the model's.
/// - family names the likelihood. AUTO is refused (DBARTS_INVALID_ARGUMENT);
///   GAUSSIAN to STUDENT are created; MULTINOMIAL and every larger value are
///   reserved and refused (DBARTS_UNSUPPORTED). No value is ever renumbered.
/// - A field is read only under the families named beside it, a set that may
///   grow and never shrinks. trials is refused outside its families rather than
///   left unread.
/// - An array of structs that a later description adds is read at the element
///   size the caller states, once, for the array.
///
/// Every pointer is borrowed for the creation alone, with one exception: a
/// compressed sparse column of x stays the caller's arrays, which must outlive
/// the sampler. The two sources are pointers so that the struct they name may
/// grow by its own rule.
typedef struct dbarts_sampler_spec_t {
  size_t structSize; ///< caller sets to sizeof(dbarts_sampler_spec)

  /* the data; n and p are x's rows and columns */
  /// The predictors, whose columnTypes and categoryCounts are READ here, as
  /// nothing else fixes them: a NULL columnTypes is all ordinal, and a count of
  /// 0 the largest code plus one.
  const dbarts_predictor_source* x;
  /// n responses: numbers under GAUSSIAN and STUDENT, 0 or 1 under PROBIT and
  /// LOGISTIC, the successes under LOGISTIC with trials, log times under AFT,
  /// levels counted from 1 under ORDINAL, counts under NBINOM.
  const double* y;
  const double* trials;         ///< LOGISTIC: n trial counts, NULL for a 0/1 y
  const double* weights;        ///< n of them, or NULL
  int weightsType;              ///< a dbarts_weights_type, read with weights
  const double* offset;         ///< n of them, or NULL
  const double* survivalStatus; ///< AFT: n of them, 1 an event, 0 censored
  const dbarts_predictor_source* xTest; ///< NULL or 0 rows for no test set
  const double* testOffset;     ///< one per test row, or NULL
  uint32_t numCuts;             ///< the most cuts of every numeric column, 1
                                ///< to 65533
  const uint32_t* maxNumCuts;   ///< p of them in numCuts' place, or NULL
  int useQuantiles;             ///< cut at quantiles rather than evenly

  /* the family */
  int family;             ///< a dbarts_family, GAUSSIAN to STUDENT
  double sigmaEstimate;   ///< GAUSSIAN, STUDENT, AFT: the residual sd at the start
  int sigmaIsFixed;       ///< those: hold it there, and read no prior
  double sigmaPriorDf;    ///< those: the chi-squared prior's df
  double sigmaPriorScale; ///< those: qchisq(1 - q, df) / df, q the prior
                          ///< probability that the sd is below sigmaEstimate
  double residualDf;      ///< STUDENT: positive fixes it, 0 estimates it
  size_t numCategories;   ///< ORDINAL: the levels, at least 2
  double shape;           ///< NBINOM: positive fixes it, else estimated

  /* the leaf prior */
  double k;           ///< the prior's sd of the whole fit is nodeScale over k
  double nodeScale;   ///< under GAUSSIAN, STUDENT and AFT on the response,
                      ///< less its offset, scaled to run from -0.5 to 0.5;
                      ///< elsewhere on the latent one
  double namedSd;     ///< the prior's sd in the response's units in place of
                      ///< nodeScale over k, 0 for none
  int kIsDrawn;       ///< draw k under a chi prior, starting at k
  double kPriorDf;    ///< read with kIsDrawn
  double kPriorScale; ///< read with kIsDrawn; may be infinite

  /* the tree prior */
  size_t numTrees;
  double base, power; ///< a node at depth d splits with probability
                      ///< base / (1 + d)^power
  /// The probability of a split on each column: p of them, none negative, that
  /// sum to 1 (to 1.5e-8), refused otherwise; NULL for equal ones.
  const double* splitProbabilities;
  /// Draw them instead, under a symmetric Dirichlet prior whose p parameters
  /// sum to alpha, where alpha / (alpha + dartRho) has a Beta(dartA, dartB)
  /// prior. The fields below are read with it.
  int useDart;
  double dartA, dartB;    ///< a smaller dartA favors fewer columns
  double dartRho;         ///< 0 for p
  double dartAlpha;       ///< alpha, or where dartUpdateAlpha its first value
  int dartUpdateAlpha;    ///< draw alpha
  size_t dartUpdateDelay; ///< iterations before the first draw of them

  /* the run */
  size_t numChains;
  size_t numThreads;
  size_t numThin;           ///< keep every numThin-th iteration
  int keepTrees;
  size_t numSamplesToStore; ///< draws of trees kept a chain, with keepTrees
  int verbose;
  size_t printEvery;        ///< with verbose, kept iterations between lines; at
                            ///< least 1 even without it
  int singlePrecisionResidual; ///< GAUSSIAN only
  /// Either hasSeed with seed, every value of which is valid and from which
  /// each chain's own is drawn, or chainSeeds, numChains of them used as they
  /// stand; chainSeeds is read first. A description with neither is refused.
  int hasSeed;
  uint32_t seed;
  const uint32_t* chainSeeds;

  /* the engine's limits: the first changes what is proposed, the middle two
     the time alone, and the last the time, the memory and the rounding */
  /// A forest grown from its roots tries every way of splitting a categorical
  /// column's levels in two where at most this many, 2 to 30, reach the node,
  /// and past it only the cuts of those levels sorted by their means.
  size_t categoricalExhaustiveCap;
  /// Test rows at which a chain shares their fitting among its threads, 0 for
  /// any number.
  size_t testFitParallelCutoff;
  /// Rows times trees times draws at which a prediction is shared among the
  /// threads, 0 for the initializer's.
  size_t predictParallelCutoff;
  /// The fraction of rows a compressed sparse column of x stores a value for,
  /// 0 to 1, at or below which the column is kept sparse.
  double sparseDensityThreshold;
  /* The struct ends on a double, so it has no tail padding an appended field
     could fall into. */
} dbarts_sampler_spec;

/// Value-initializer: sets structSize, dbarts()'s defaults for a gaussian
/// response where they are numbers, NULL for every vector and no seed. Every
/// member is spelled out in order; a later field is 0 here unless its own
/// default says otherwise.
///   dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;
#define DBARTS_SAMPLER_SPEC_INIT \
  { sizeof(dbarts_sampler_spec), \
    /* x to testOffset */ NULL, NULL, NULL, NULL, DBARTS_WEIGHTS_PRECISION, \
    NULL, NULL, NULL, NULL, \
    /* numCuts, maxNumCuts, useQuantiles */ 100, NULL, 0, \
    /* family; sigma's estimate, fixed, df, scale */ DBARTS_FAMILY_GAUSSIAN, \
    0.0, 0, 3.0, 0.19479145805172779, \
    /* residualDf, numCategories, shape */ 0.0, 0, 0.0, \
    /* k, nodeScale, namedSd, kIsDrawn, kPriorDf, kPriorScale */ 2.0, 0.5, \
    0.0, 0, 1.5, 2.0, \
    /* numTrees, base, power, splitProbabilities */ 75, 0.95, 2.0, NULL, \
    /* useDart, a, b, rho, alpha, updateAlpha, updateDelay */ 0, 0.5, 1.0, \
    0.0, 1.0, 1, 100, \
    /* numChains, numThreads, numThin */ 4, 1, 1, \
    /* keepTrees, numSamplesToStore, verbose, printEvery */ 0, 0, 0, 100, \
    /* singlePrecisionResidual, hasSeed, seed, chainSeeds */ 0, 0, 0, NULL, \
    /* the engine's limits */ 10, 65536, 50000, 0.2 }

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
  /// Once changed between sweeps, a chain draws fresh only the Polya-Gamma
  /// latents of the rows the change marked, not every row's from then on.
  int skipsFreshLatents;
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
