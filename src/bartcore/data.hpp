#ifndef BARTCORE_DATA_HPP
#define BARTCORE_DATA_HPP

#include <algorithm>
#include <atomic>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <type_traits>
#include <vector>

#include <misc/linearAlgebra.h>
#include "compiler.hpp"
#include "paths.hpp"

namespace bartcore {

using std::size_t;

/// The component tests' access to engine state no production path reads: each
/// class holding such state befriends it, and only the tests define it.
struct TestPeer;

/// Predictor code type: the per-cell quantized ordinal rank or categorical
/// code. uint16_t caps a column at maxNumCutsRepresentable cuts, keeping every
/// real code below naCode (0xFFFF), the reserved missing marker.
using xint_t = std::uint16_t;

/// Per-observation GATHER INDEX type for lists of rows (RowScratch): a
/// subscript into the n-length columns, narrowed from size_t to halve them.
/// Must match the C kernel index type misc_index_t (pinned by a static_assert
/// in tree.hpp); DISTINCT from length/count storage, which stays size_t. Capped
/// by a guard that refuses numObservations > UINT32_MAX at ingestion.
using index_t = std::uint32_t;

/// Reserved code for a missing ordinal value; cut counts cap below it so
/// real codes (which reach numCuts) never collide.
constexpr xint_t naCode = 0xFFFFu;

/// The most cuts one ordinal column's grid can carry, 65533. It is not a
/// tuning choice: an ordinal cell holds a rank in [0, numCuts], naCode is
/// spent on missing, and 16 bits leave exactly this many cuts. ABOVE it the
/// store REFUSES the build rather than quantizing onto a grid the caller did
/// not ask for - the level caps below have always refused by name and the cut
/// cap now matches them. Reaching it takes a deliberate request: the
/// per-column count is min(n.cuts, distinct values - 1) against a default
/// n.cuts of 100, and a full 65533-cut grid is not itself markedly more
/// expensive than a small one, so nothing but an explicit ask arrives here.
/// Widening the code past 16 bits is a separate change: it doubles the
/// predictor codes, which every split reads.
constexpr std::uint32_t maxNumCutsRepresentable = 0xFFFDu;

/// The missing marker of a HOST's int32 code channel (PredictorSource's
/// denseCodes), which is a different reservation from naCode: the minimum
/// int32, so every other value is a candidate level code and no real code is
/// spent. Distinct again from the code a missing value takes in the store,
/// missingCategoryCode below - the channel is what a host hands over, the
/// store's code is what quantization writes.
constexpr std::int32_t naDenseCode =
  std::numeric_limits<std::int32_t>::min();

/// The largest int32 code c for which (double)c <= \p value, widened to
/// int64 so both ends of the double range clamp rather than wrap. Exact:
/// every int32 converts to a double without rounding, so (double)c <= value
/// is c <= floor(value). A NaN value admits no code, which is what the
/// double comparison it stands in for does. The flat replay reads it once
/// per node so a coded column's threshold rule runs without converting a
/// cell.
inline std::int64_t codeThresholdBelow(double value) {
  // NaN, or under every int32: nothing is at or below it
  if (!(value >= -2147483649.0))
    return std::numeric_limits<std::int64_t>::min();
  if (value >= 2147483647.0) return 2147483647;
  return static_cast<std::int64_t>(std::floor(value));
}

/// Missing categorical values take a category position above the real ones
/// so the reachable-mask machinery routes them like any other category: the
/// fixed position 63 (the top of the rule word) for columns whose mask is
/// inline, position K for pooled columns of K > 63 categories.
constexpr std::uint32_t naCategory = 63;

/// Words a categorical mask occupies: category bits 0..K-1 plus the
/// missing-direction position (63 inline, K pooled), ceil((K + 1) / 64).
constexpr size_t maskWordsForCount(std::uint32_t numCategories) {
  return (static_cast<size_t>(numCategories) + 64) / 64;
}

/// The reserved code a missing value takes in a categorical column.
constexpr xint_t missingCategoryCode(std::uint32_t numCategories) {
  return maskWordsForCount(numCategories) > 1
    ? static_cast<xint_t>(numCategories)
    : static_cast<xint_t>(naCategory);
}

// Multi-word masks over a factor's levels: position b lives at bit b % 64 of
// word b / 64.
inline bool maskTestBit(const std::uint64_t* words, std::uint32_t bit) {
  return ((words[bit >> 6] >> (bit & 63u)) & 1u) != 0;
}
inline void maskSetBit(std::uint64_t* words, std::uint32_t bit) {
  words[bit >> 6] |= 1ull << (bit & 63u);
}
inline void maskClearBit(std::uint64_t* words, std::uint32_t bit) {
  words[bit >> 6] &= ~(1ull << (bit & 63u));
}
inline size_t maskPopcount(const std::uint64_t* words, size_t numWords) {
  size_t result = 0;
  for (size_t w = 0; w < numWords; ++w)
    result += static_cast<size_t>(std::popcount(words[w]));
  return result;
}

inline bool isNA(double value) { return value != value; }

/// How many of the \p numCuts increasing points at \p cuts lie below
/// \p value, the answer of std::lower_bound: a search that takes no branch on a
/// comparison, half of which a processor would guess wrong on a predictor in
/// no order.
inline size_t countCutsBelow(const double* cuts, size_t numCuts,
                             double value) {
  if (numCuts == 0) return 0;
  const double* first = cuts;
  while (numCuts > 1) {
    const size_t half = numCuts / 2;
    first += static_cast<size_t>(first[half - 1] < value) * half;
    numCuts -= half;
  }
  return static_cast<size_t>(first - cuts) + (*first < value);
}

/// Where the splits on a column go when its cut grid is replaced: each keeps
/// its position, rescaled when the grid's count changes, or moves to the new
/// point nearest its old threshold's value.
enum class SplitPlacement { byPosition, byValue };

/// Whether an ordinal column's grid of numCuts points is one the store can
/// hold: 1 to maxNumCutsRepresentable cuts, all finite, and strictly
/// increasing, so each point is held once and a split's value names one
/// position. Finite ends and a strict increase make every point finite, and a
/// NaN fails the negated comparison, so the loop catches it past the first
/// cut.
inline bool cutGridIsValid(const double* cuts, size_t numCuts) {
  if (numCuts < 1 || numCuts > maxNumCutsRepresentable ||
      !std::isfinite(cuts[0]) || !std::isfinite(cuts[numCuts - 1]))
    return false;
  for (size_t k = 1; k < numCuts; ++k)
    if (!(cuts[k] > cuts[k - 1])) return false;
  return true;
}

/// Whether \p mass can weigh a grid of numCuts points (ColumnStore::cutMass):
/// empty, the points equally likely, or numCuts + 1 finite values strictly
/// increasing, so every weight and every sum of them is finite and positive.
inline bool cutMassIsValid(const std::vector<double>& mass, size_t numCuts) {
  if (mass.empty()) return true;
  if (mass.size() != numCuts + 1 || !std::isfinite(mass[0])) return false;
  for (size_t k = 1; k < mass.size(); ++k)
    if (!(mass[k] > mass[k - 1]) || !std::isfinite(mass[k] - mass[0]))
      return false;
  return true;
}

/// Cut grids a host hands a build in place of deriving them, as a sampler
/// re-created from its host's record takes the grid the record holds. Both
/// are borrowed for the build alone. points, when non-null, has one entry per
/// column: a numeric column's grid, which must pass cutGridIsValid, or empty
/// to derive it; a factor column's entry is not read, its grid being its level
/// table's. mass, when non-null, is parallel to points: a column's weights,
/// which must pass cutMassIsValid against its points, or empty for points
/// equally likely. The host checks both; the build trusts them.
struct SuppliedCutGrid {
  const std::vector<std::vector<double>>* points = nullptr;
  const std::vector<std::vector<double>>* mass = nullptr;

  bool suppliesColumn(size_t j) const {
    return points != nullptr && !(*points)[j].empty();
  }
};

/// A linear leaf's covariate standardization a host hands a build in place of
/// deriving it, as a sampler re-created from its host's record takes the one
/// the record holds. Borrowed for the build alone, each one value per
/// designated column when non-null: centers finite or, for a column the record
/// does not give, not a number, which derives its center and scale; scales
/// finite and positive or, for a column without spread, not a number, which
/// divides by 1. Null centers derives the standardization. The host checks the
/// values; the build trusts them.
struct SuppliedStandardization {
  const double* centers = nullptr;
  const double* scales = nullptr;
};

/// One forest's amplitude basis at the test rows: numTestObservations rows of
/// \c numColumns values, ROW-major and borrowed. Null for a forest with no
/// basis, whose one amplitude multiplies every row.
struct TestBasis {
  const double* values = nullptr;
  size_t numColumns = 1;
};

/// A multinomial coupling's response over a whole-data replacement's rows
/// (DataReplacement::categoryCounts), each borrowed for the sampler's life
/// as y is: the n x K counts, category-major, their per-row trials, the
/// n x K category offset and the nTest x K category test offset, each offset
/// null for none. The case weights ride the replacement's own weights.
struct CategoryCounts {
  const int* counts = nullptr;
  const double* trials = nullptr;
  const double* offset = nullptr;
  const double* testOffset = nullptr;
};

/// What a whole-data replacement does with a value the sampler derived from
/// its data: derives it again over the new data, keeps the one in force, or
/// takes the one the host supplies.
enum class DerivedValueChoice { derive, keep, supply };

/// A whole-data replacement's choice for each derived value
/// (Sampler::setData); the default derives all three and moves splits by
/// value. placement is where the splits on a column go when a derivation
/// replaces its grid; a supplied grid other than the one in force moves them
/// by value, and a kept one moves none. suppliedGrid is read under supply, a
/// numeric column without an entry deriving; suppliedStandardization under
/// supply; rangeMin and rangeMax under supply, in the form a chain's getScale
/// reports, and ignored by a family that carries no units. activeRows is the
/// new rows' 0/1 mask, one value per row, null for none, in place of whatever
/// mask is in force: a derived transform and a derived leaf standardization are
/// read from the rows it keeps, as a creation reads them, and it goes in before
/// a leaf merges. Borrowed for the call; the host checks the values.
/// maxNumCuts, one per column, and useQuantiles are what a grid is derived at
/// by this call and by any refresh after it; a null maxNumCuts keeps both of
/// those in force. Each family reads its own trials: trials are a binomial
/// response's new per-row trials, the successes in the new y, borrowed for the
/// sampler's life as y is and non-null exactly where the response holds trials;
/// categoryCounts are a multinomial coupling's new rows, their trials among
/// them, non-null exactly where the coupling owns its counts. varied and
/// levelsSeen, the caller's record of these rows, are SamplerOptions'.
struct DataReplacement {
  DerivedValueChoice grid = DerivedValueChoice::derive;
  SplitPlacement placement = SplitPlacement::byValue;
  SuppliedCutGrid suppliedGrid;
  const std::uint8_t* varied = nullptr;
  const std::vector<std::vector<std::uint32_t>>* levelsSeen = nullptr;
  DerivedValueChoice standardization = DerivedValueChoice::derive;
  SuppliedStandardization suppliedStandardization;
  DerivedValueChoice range = DerivedValueChoice::derive;
  double rangeMin = 0.0, rangeMax = 0.0;
  const double* activeRows = nullptr;
  bool tooFewUnitsIn = false;  // as SamplerOptions::tooFewUnitsIn
  const std::uint32_t* maxNumCuts = nullptr;
  bool useQuantiles = false;
  const double* trials = nullptr;
  const CategoryCounts* categoryCounts = nullptr;
};

/// The leaf covariate constants a predictor update leaves in force, which
/// its new values are tested under before anything moves
/// (Sampler::setPredictor): those in force, or, at \p rederive, those the
/// host's re-derivation after it takes over the rows in, every one kept where
/// \p tooFewUnitsIn says too few of the host's units are in
/// (Sampler::rederiveStandardization, called with the same tooFewUnitsIn).
struct StandardizationUpdate {
  bool rederive = false;
  bool tooFewUnitsIn = false;
};

/// One dense column's raw as ingestion reads it: the host's doubles, or its
/// int32 level codes. Exactly one channel is present, so isCoded discriminates
/// and at() serves either - a code widens, and naDenseCode becomes the NaN
/// every double-typed consumer already tests for. The code channel exists so a
/// host whose factor columns are integers hands them over as integers: the
/// widen-then-narrow round trip through a transient double block is what it
/// removes, and the codes it carries are the same integers that block held.
struct DenseColumnValues {
  const double* values = nullptr;
  const std::int32_t* codes = nullptr;

  DenseColumnValues() = default;
  // implicit from either channel, so a caller that has only one spells only
  // that one
  DenseColumnValues(const double* values_) : values(values_) {}
  DenseColumnValues(const std::int32_t* codes_) : codes(codes_) {}

  bool isCoded() const { return codes != nullptr; }
  bool isPresent() const { return values != nullptr || codes != nullptr; }
  double at(size_t i) const {
    if (codes == nullptr) return values[i];
    return codes[i] == naDenseCode
      ? std::numeric_limits<double>::quiet_NaN()
      : static_cast<double>(codes[i]);
  }
};

/// Makes \p held a copy of the \p numRows values at \p values, or empty where
/// \p values is null: how the owner of a per-row vector that may be absent, a
/// mask or weights, holds it. Storage in hand is reused.
inline void copyOrClear(std::vector<double>& held, const double* values,
                        std::size_t numRows) {
  if (values == nullptr) held.clear();
  else held.assign(values, values + numRows);
}

/// The rows a leaf covariate's center and scale are derived over
/// (Sampler::leafRowsFrom): \p rows a nonzero byte per training row in the
/// likelihood, null for every row; \p tooFewIn true where fewer than two rows
/// are in, or fewer than two distinct response values are in
/// (Sampler::withResponseFallback), and every row is read in their place.
/// Membership only under precision weights: a row's weight never enters the
/// numbers. Under frequency weights \p counts names them, borrowed, and the
/// numbers are those of the rows written out that many times, where every row
/// is read in place of the rows in as well, a count of 0 then read as 1
/// (fallbackCounts); null under precision.
struct LeafRows {
  const std::uint8_t* rows = nullptr;
  bool tooFewIn = false;
  const double* counts = nullptr;

  /// Whether row \p i, holding \p value, is read: it is in, its value is
  /// observed and its count, where there are counts, is positive. The one
  /// statement of the rule; every reader of a leaf covariate's rows asks it.
  bool reads(std::size_t i, double value) const {
    return (rows == nullptr || rows[i] != 0) && !isNA(value) &&
           (counts == nullptr || counts[i] > 0.0);
  }
  /// The number of rows row \p i stands for: its count, or 1 without counts.
  double countAt(std::size_t i) const {
    return counts == nullptr ? 1.0 : counts[i];
  }
};

/// The rows a whole-data replacement reads a leaf covariate at: \p derive,
/// those the new constants are derived over; \p before and \p after, those
/// the mark of the constants is read at (standardizedColumnHasSpread), the
/// rows in the likelihood before the replacement, under the old weights, mask
/// and trials, and after it, under the new.
struct ReplacementLeafRows {
  LeafRows derive;
  LeafRows before;
  LeafRows after;
};

/// Whether a total of frequency counts over \p numRowsRead rows is above 1, so
/// that a sample sd over them has a positive divisor, the total less one. A
/// total within its sum's rounding of 1 is not: weights rescaled to sum to 1
/// can sum to 1 plus a few units in the last place, a divisor of that rounding
/// in place of none. Whole counts sum exactly and are unaffected.
inline bool countTotalIsAboveOne(double totalCount, std::size_t numRowsRead) {
  return totalCount - 1.0 >
         static_cast<double>(numRowsRead) *
           std::numeric_limits<double>::epsilon() * totalCount;
}

/// The relative spread under which a leaf covariate's values cannot be told
/// from rounding: a centered and scaled column whose spread is under this
/// multiple of its size holds rounding noise and nothing else.
constexpr double leafSpreadTolerance =
  64.0 * std::numeric_limits<double>::epsilon();

/// What the values a leaf covariate's moments read hold: \c spread, a scale to
/// take; \c oneValue, every value read the same; \c noValue, no row read; or
/// \c rounding, values whose spread about their center is under
/// leafSpreadTolerance of their size, ||z - center|| < leafSpreadTolerance
/// ||z||. Every reading but \c spread leaves no scale to take.
enum class LeafCovariateReading : std::uint8_t {
  spread,
  oneValue,
  noValue,
  rounding
};

/// A leaf covariate's center and scale and what its values hold
/// (standardizationMomentsForColumn).
struct LeafCovariateMoments {
  double center = 0.0;
  double scale = 1.0;
  LeafCovariateReading reading = LeafCovariateReading::noValue;

  bool hasSpread() const { return reading == LeafCovariateReading::spread; }
};

/// A leaf covariate's center and scale over the rows \p rows reads
/// (LeafRows::reads) of a raw column of \p n values, each row at its count
/// where \p rows carries counts, as the rows written out that many times: the
/// leaf's standardization constants. One definition, so a full-rows view
/// standardizes bit-identically to a sampler over the raw data.
///
/// The center is the mean of the values read, corrected by the mean of their
/// deviations from it, good to about one rounding whatever the number of
/// rows; the scale is the sample sd about it, its divisor the total count
/// less one. Both are taken over the values scaled by the power of two that
/// brings the largest magnitude read into [0.5, 1), so no sum overflows or
/// underflows short of values 2^1074 below the largest, whose squares fall
/// below the sums' rounding anyway; the scaling moves no bit in the normal
/// range. A column of denormals takes its scale to the denormal grid.
///
/// Where the values hold no scale (LeafCovariateReading), the scale is the
/// placeholder 1 and the center is: the one value exactly, so every row reads
/// zero; 0 where no row is read; the corrected center where the spread is
/// rounding, so every row reads within rounding of zero. A total count not
/// above 1 (countTotalIsAboveOne) leaves spread at the placeholder scale.
///
/// A value read that is infinite leaves the moments not finite. The scale
/// itself can overflow, at values whose spread is near the largest double,
/// and can round to zero on the denormal grid. The caller tests the values
/// and the constants it installs (standardizationBreak).
[[nodiscard]] inline LeafCovariateMoments
standardizationMomentsForColumn(const double* column, std::size_t n,
                                const LeafRows& rows = {}) {
  double largest = 0.0, totalCount = 0.0, first = 0.0;
  std::size_t numRowsRead = 0;
  bool oneValue = true;
  for (std::size_t i = 0; i < n; ++i) {
    if (!rows.reads(i, column[i])) continue;
    if (numRowsRead == 0) first = column[i];
    else if (column[i] != first) oneValue = false;
    largest = std::max(largest, std::fabs(column[i]));
    totalCount += rows.countAt(i);
    ++numRowsRead;
  }
  if (numRowsRead == 0) return {0.0, 1.0, LeafCovariateReading::noValue};
  if (oneValue) return {first, 1.0, LeafCovariateReading::oneValue};

  int exponent;
  (void) std::frexp(largest, &exponent);
  double total = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    if (rows.reads(i, column[i]))
      total += rows.countAt(i) * std::ldexp(column[i], -exponent);
  double mean = total / totalCount;

  // about the mean through the sum: the deviations' total corrects it, and
  // takes its square out of their sum of squares, which is then exactly the
  // sum about the corrected center
  double deviation = 0.0, squares = 0.0, size = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!rows.reads(i, column[i])) continue;
    double count = rows.countAt(i);
    double value = std::ldexp(column[i], -exponent);
    double difference = value - mean;
    deviation += count * difference;
    squares += count * (difference * difference);
    size += count * (value * value);
  }
  double center = std::ldexp(mean + deviation / totalCount, exponent);
  double sumOfSquares = squares - deviation * deviation / totalCount;
  if (sumOfSquares < leafSpreadTolerance * leafSpreadTolerance * size)
    return {center, 1.0, LeafCovariateReading::rounding};
  double scale = countTotalIsAboveOne(totalCount, numRowsRead)
    ? std::ldexp(std::sqrt(sumOfSquares / (totalCount - 1.0)), exponent)
    : 1.0;
  return {center, scale, LeafCovariateReading::spread};
}

/// Whether the values z of a raw column of \p n values over the rows \p rows
/// reads (LeafRows::reads), each at its count, sit within rounding of
/// \p center: ||z - center|| < leafSpreadTolerance ||z||, the test of the
/// rows written out. False where fewer than two rows are read. Both norms are
/// taken over the values scaled by a power of two, which is exact and cannot
/// overflow or underflow. The spread about a center already in force; the
/// moments (standardizationMomentsForColumn) test it about their own.
inline bool deviationIsRounding(const double* column, std::size_t n,
                                double center, const LeafRows& rows = {}) {
  double largest = 0.0;
  std::size_t numRowsRead = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!rows.reads(i, column[i])) continue;
    largest = std::max(largest, std::fabs(column[i]));
    ++numRowsRead;
  }
  if (numRowsRead < 2 || !(largest > 0.0) || !std::isfinite(largest))
    return false;
  int exponent;
  (void) std::frexp(largest, &exponent);
  double scaledCenter = std::ldexp(center, -exponent);
  double spread = 0.0, size = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!rows.reads(i, column[i])) continue;
    double value = std::ldexp(column[i], -exponent);
    double count = rows.countAt(i);
    spread += count * ((value - scaledCenter) * (value - scaledCenter));
    size += count * (value * value);
  }
  return spread < leafSpreadTolerance * leafSpreadTolerance * size;
}

/// Where a leaf covariate's values and the center and scale they are gathered
/// under fail to give a finite standardized value (standardizationBreak):
/// \c infinite, a value that is infinite; \c infiniteScale or \c zeroScale, a
/// scale that is not a positive finite number; \c overflow, a value whose
/// distance from the center, divided by the scale, is not finite. \c row is
/// the row of an infinite or overflowing value.
struct StandardizationBreak {
  enum class Kind : std::uint8_t {
    none,
    infinite,
    infiniteScale,
    zeroScale,
    overflow
  };
  Kind kind = Kind::none;
  std::size_t row = 0;

  explicit operator bool() const { return kind != Kind::none; }
};

/// Whether a raw column of \p n values gathers to a finite standardized value
/// on every row under \p center and \p scale, as a leaf gathers it, (z -
/// center) / scale, a missing value reading zero. Every row is read, in the
/// likelihood or not: a row out returns through the weights, the mask or a
/// fold without its value being installed again, so an install is the one
/// place a value can be tested. The first infinite value is found ahead of
/// everything else, then a scale that is not a positive finite number, then
/// the first value that overflows.
inline StandardizationBreak standardizationBreak(const double* column,
                                                 std::size_t n, double center,
                                                 double scale) {
  using Kind = StandardizationBreak::Kind;
  for (std::size_t i = 0; i < n; ++i)
    if (std::isinf(column[i])) return {Kind::infinite, i};
  if (!std::isfinite(scale)) return {Kind::infiniteScale, 0};
  if (!(scale > 0.0)) return {Kind::zeroScale, 0};
  for (std::size_t i = 0; i < n; ++i)
    if (!isNA(column[i]) && !std::isfinite((column[i] - center) / scale))
      return {Kind::overflow, i};
  return {};
}

/// A column's semantic kind, which fixes how its values are read. A numeric
/// column quantizes real values against cut points; a categorical column
/// holds integer category codes 0..numCategories-1 directly; an ordered
/// factor holds level codes whose order is meaningful, so it quantizes
/// against cut points over those codes. The values are pinned: 0 and 1 are
/// the two the shipped C API has always carried, and the third is appended.
///
/// Splitting is the SEPARATE, derived axis - splitsBySubset below - because
/// only the two ends of the pipeline (grid construction, ingestion
/// validation, reporting) care which kind a column is, while every rule,
/// scan, mask and replay site cares only whether it partitions by subset
/// mask or by threshold. Masks of up to 63 categories live inline in the
/// rule word (and inline in the flattened node); wider columns pool their
/// mask words per tree and the flattened format references them through a
/// side channel. Codes must fit xint_t, including the reserved missing code
/// K of a pooled column.
enum class ColumnKind : std::uint8_t {
  numeric = 0,
  categorical = 1,
  orderedFactor = 2
};

/// The mechanic axis: whether a column's rules partition its codes by a
/// subset mask rather than by a threshold on their order. One definition,
/// read through ColumnStore::splitsBySubset, PredictorSource::splitsBySubset,
/// and directly wherever only a bare type channel is in hand.
constexpr bool kindSplitsBySubset(ColumnKind kind) {
  return kind == ColumnKind::categorical;
}

/// The most levels a categorical column can carry, 65535: codes 0..K-1 plus
/// the missing position above them, which is all a 16-bit code holds. Above
/// it the R surface refuses by name before the store is touched, and
/// levelCodeIsRepresentable refuses for a host that drives the engine
/// directly. No design that arrives on its own is near it - a 65535-level
/// factor needs at least that many rows to be non-degenerate - so this bounds
/// the representation rather than a workload.
constexpr std::uint32_t maxCategories = 0xFFFFu;

/// The most levels a factor column of a kind can carry. A categorical column
/// spends codes 0..K-1 plus a missing position above them, which xint_t holds
/// while K reaches maxCategories. An ordered factor spends one more: the
/// upper bin of its K - 1 midpoint grid, so that grid must fit
/// maxNumCutsRepresentable and the kind's ceiling stops one lower - 65534.
/// Read only for a factor column. Above either ceiling the R surface refuses
/// by name, and a host driving the engine directly is refused at the build's
/// own level-count check; neither ceiling is reachable by a design that was
/// not built to reach it.
constexpr std::uint32_t maxLevelsForKind(ColumnKind kind) {
  return kindSplitsBySubset(kind) ? maxCategories
                                  : maxNumCutsRepresentable + 1u;
}

/// The count a factor column's level-code sweep reports when some cell is not
/// a representable level code. Above every real count, which maxCategories
/// bounds.
constexpr std::uint32_t invalidCategoryCount = 0xFFFFFFFFu;

/// Whether a factor cell is a level code the store can hold: a whole number
/// in [0, maxCategories), or missing. The two kinds need it for different
/// reasons. A CATEGORICAL cell is narrowed to xint_t by a bare cast, which is
/// undefined outside that range, and a code past its column's count shifts
/// past an inline category mask or over-reads a pooled one. An ORDERED FACTOR
/// cell takes the ordinal arm instead, where the cast is safe and the reason
/// is the model: a value that is not one of the declared levels has no
/// position on a grid built from the level table. The R bridge refuses both
/// before the store is touched, so this exists for the header-only engine -
/// bartcore driven without that bridge - which has no other check between a
/// host's values and the store.
inline bool levelCodeIsRepresentable(double value) {
  return isNA(value) ||
         (value >= 0.0 && value < static_cast<double>(maxCategories) &&
          value == static_cast<double>(static_cast<std::uint32_t>(value)));
}

/// The same over the int32 code channel, where integrality is free and the
/// missing marker is naDenseCode rather than a NaN. Signed throughout: reading
/// naDenseCode as unsigned would make it the largest count in the column and
/// inflate K past the tier the mask machinery sizes from it.
inline bool levelCodeIsRepresentable(std::int32_t code) {
  return code == naDenseCode ||
         (code >= 0 && code < static_cast<std::int32_t>(maxCategories));
}

/// CSC-built columns at or below this nonzero fraction take rank-bitmap
/// storage; denser ones densify their codes. It buys predictor memory with
/// gather time, and both halves are real at 0.2: the rank decode adds over a
/// third to a sweep just below the threshold, while the dense side's cost
/// stays flat across density, and the sparse store holds several times less
/// memory than the dense one there. Raising it trades more time for less
/// memory and lowering it the reverse, and the right price depends on the
/// workload rather than on anything the engine can measure for itself. Read
/// at BUILD, so it fixes a column's layout for the store's life.
constexpr double sparseDensityThreshold = 0.2;

/// The number of bits set in \p x, by adding neighboring counts two, four and
/// eight bits wide.
constexpr int sumBits(std::uint64_t x) {
  x -= (x >> 1) & 0x5555555555555555u;
  x = (x & 0x3333333333333333u) + ((x >> 2) & 0x3333333333333333u);
  x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0Fu;
  return static_cast<int>((x * 0x0101010101010101u) >> 56);
}

/// The number of bits set in \p x, for loops that ask once a row: without a
/// count instruction to use, which x86 builds are not given unless asked for,
/// gcc makes std::popcount a call.
inline int countBits(std::uint64_t x) {
#if defined(__aarch64__) || defined(__POPCNT__)
  return std::popcount(x);
#else
  return sumBits(x);
#endif
}

/// Rank-bitmap hot storage of a sparse ordinal column: code(i) is zeroCode
/// when bit i is clear, otherwise the packed nonzero code at rank(i), an
/// O(1) word rank plus masked popcount. The pattern (bits, wordRanks) is
/// fixed at build; re-quantization rewrites nzCodes and zeroCode only.
struct SparseColumnData {
  std::vector<std::uint64_t> bits;       // ceil(n / 64) words
  std::vector<std::uint32_t> wordRanks;  // nonzeros before each word
  std::vector<xint_t> nzCodes;           // ascending-row order
  xint_t zeroCode = 0;

  /// The code of row \p i. Many loops read it once a row, and gcc left to its
  /// size estimate has some of them call it: a split of the rows then takes a
  /// third longer.
  BARTCORE_ALWAYS_INLINE xint_t at(size_t i) const {
    std::uint64_t word = bits[i >> 6];
    std::uint64_t bit = std::uint64_t{1} << (i & 63u);
    if ((word & bit) == 0) return zeroCode;
    return nzCodes[wordRanks[i >> 6] +
                   static_cast<size_t>(countBits(word & (bit - 1u)))];
  }
};

/// A CSC column's borrowed slices, kept for re-quantization; rows within a
/// column are unique and in range (the host validates before building).
struct CscColumnSlice {
  const double* values = nullptr;
  const int* rows = nullptr;
  size_t numNonzero = 0;
};

/// Where one column's codes live and what re-quantization reads. The
/// discriminator is where the RAW a re-quantize reads lives, not who owns the
/// codes: every kind's codes are the store's.
enum class ColumnSourceKind : std::uint8_t {
  denseCallSupplied,  // dense codes in codes[]; the raw arrives with the call
                      // (train: the call-time x; test: none - the test store
                      // owns every raw it keeps)
  denseResident,      // dense codes in codes[]; the raw lives in the store, at
                      // residentRaw, a slice of the side's owned dense block
  denseCodesOnly,     // dense codes in codes[] and NO raw anywhere: a factor
                      // column's cells are level codes, which the codes
                      // already carry, and its grid follows the level table
                      // rather than its values, so it never re-quantizes
  cscRank,            // rank-bitmap in the side's sparseColumns[rankSlot];
                      // re-quantize from slice
  cscDensified        // dense codes in codes[]; re-quantize from slice
};

/// A per-column source descriptor: one instance per column of a row set,
/// carried in a vector sized to numPredictors on every built store. The kind
/// names WHICH POOL the column's raw lives in - the store's own double block
/// (denseResident), the caller's matrix (denseCallSupplied), the retained CSC
/// nonzeros (the two CSC kinds), or none at all (denseCodesOnly) - so "this
/// column has no double" is a state the descriptor states rather than a null a
/// reader must know to expect. The discriminated fields are read only for the
/// kinds that own them (rankSlot for cscRank; residentRaw for denseResident;
/// slice for the two CSC kinds; declaredCategoryCount for any factor column
/// whose host declared a level table, train-side only, and refCode for
/// CSC-backed categorical columns on both sides). denseCodesOnly reads none of
/// them.
struct ColumnSource {
  ColumnSourceKind kind = ColumnSourceKind::denseCallSupplied;
  std::int32_t rankSlot = -1;          // cscRank: slot into the side's sparseColumns
  // denseResident: the store's own dense column (train: ownedDenseValues,
  // test: ownedTestValues), writable so a mutation keeps the raw current
  double* residentRaw = nullptr;
  CscColumnSlice slice;                // cscRank/cscDensified: retained nonzeros
  std::uint32_t declaredCategoryCount = 0;  // factor: declared K (train only)
  xint_t refCode = 0;                  // CSC categorical: reference-level code

  bool isCscBacked() const {
    return kind == ColumnSourceKind::cscRank ||
           kind == ColumnSourceKind::cscDensified;
  }
};

/// One borrowed view of a host's predictor values, taken by creation, test
/// ingestion, and mutation alike: the storage (a column-major dense block, a
/// CSC triple, or any mix of the two) plus the per-column typing channel the
/// grid needs. The single spelling every entrance reads, so a validation or
/// ownership rule is stated once rather than per storage kind.
///
/// Per column: columnSources == nullptr means column j is dense column j of
/// denseValues, the call's transient block; a nonnegative entry names a dense
/// column of a host-pinned denseValues; a negative one names CSC column
/// ~columnSources[j] of the triple. sourceOf(j) answers uniformly, so no
/// consumer dereferences an absent map.
///
/// The CSC triple is canonical, and every consumer - creation, test
/// ingestion, mutation, the flat replay - relies on it unchecked: column
/// pointers start at 0 and never decrease, and each column's rows are
/// strictly ascending within [0, numRows). An out-of-range row writes out of
/// bounds, a repeated one desyncs packed codes from the rank bitmap, and an
/// unsorted one is dropped by a merge. The host validates before handing it
/// over.
///
/// Ownership: everything here is borrowed for the consuming call only. A train
/// build over a MAPPED source retains what it must - the CSC slices stay
/// borrowed until a column is first mutated, and the REAL-VALUED dense columns
/// are copied into the store (ColumnStore::ownedDenseValues), so no host pins
/// a mixed build's block. A train build over an UNMAPPED source retains
/// nothing: the store re-quantizes from whatever matrix a later call hands it.
/// A test build copies every raw it KEEPS, so no borrowed pointer survives it.
/// Neither side keeps a FACTOR column's values: those are level codes, which
/// the store's own codes carry.
///
/// The grid spec (cut counts, quantile mode) is deliberately absent: it is a
/// prior, not data, and a view built from a parent store carries the parent's.
struct PredictorSource {
  size_t numRows = 0;
  size_t numColumns = 0;
  // how many settings of one set of rows the rows are, setting after setting,
  // each with the same numRows / numSettings rows in the same order. A
  // prediction goes faster for it; its values are the same to rounding whatever
  // is said here, and nothing else reads it
  size_t numSettings = 1;

  const double* denseValues = nullptr;  // column-major, numRows x its columns
  // the code channel: a second column-major block holding int32 level codes,
  // naDenseCode for missing, for the dense columns a host stores as integers.
  // Read only for a FACTOR column - a numeric column's values are real numbers
  // whatever the host holds them in, and build widens a coded one back before
  // it cuts a grid over them.
  const std::int32_t* denseCodes = nullptr;
  // per column, where a dense-backed column's slice lives when the host splits
  // its dense storage across the two channels: k >= 0 names double column k of
  // denseValues, k < 0 code column ~k of denseCodes. The two channels index
  // independently, so each is packed over the columns it serves. Null leaves
  // every dense-backed column at column sourceOf(j) of denseValues, the single
  // block every entrance took before the code channel existed.
  const std::int32_t* denseChannels = nullptr;
  const int* cscColumnPointers = nullptr;  // length of the CSC source + 1
  const int* cscRowIndices = nullptr;
  const double* cscValues = nullptr;
  const std::int32_t* columnSources = nullptr;  // length numColumns

  // the typing channel: per-column types (null for all-ordinal), the level
  // count K each categorical column's host declares (null or 0 leaves it
  // inferred from the observed codes), and the reference-level code of each
  // CSC-backed categorical column (null when none is categorical)
  const ColumnKind* columnTypes = nullptr;
  const std::uint32_t* categoryCounts = nullptr;
  const xint_t* referenceCodes = nullptr;

  /// Whether the host supplied a per-column source map; without one the
  /// columns are dense column for column.
  bool isMapped() const { return columnSources != nullptr; }

  /// Column j's source in engine convention: a nonnegative dense column, or
  /// the complement of a CSC column. An absent map is the identity.
  std::int32_t sourceOf(size_t j) const {
    return columnSources != nullptr ? columnSources[j]
                                    : static_cast<std::int32_t>(j);
  }

  ColumnKind typeOf(size_t j) const {
    return columnTypes != nullptr ? columnTypes[j] : ColumnKind::numeric;
  }

  /// The mechanic axis over the view's own typing channel; see
  /// kindSplitsBySubset.
  bool splitsBySubset(size_t j) const { return kindSplitsBySubset(typeOf(j)); }

  std::uint32_t categoryCountOf(size_t j) const {
    return categoryCounts != nullptr ? categoryCounts[j] : 0u;
  }

  xint_t referenceCodeOf(size_t j) const {
    return referenceCodes != nullptr ? referenceCodes[j] : xint_t{0};
  }

  /// Whether the host split its dense storage across the two channels, so a
  /// dense-backed column's slice is addressed through denseChannels rather
  /// than as column sourceOf(j) of denseValues.
  bool hasSplitDenseChannels() const { return denseChannels != nullptr; }

  /// Whether column j's dense values arrive as int32 codes.
  bool denseColumnIsCoded(size_t j) const {
    return denseChannels != nullptr && sourceOf(j) >= 0 && denseChannels[j] < 0;
  }

  /// Column j's dense raw, in whichever channel holds it; both pointers null
  /// for a CSC-backed column and for a view carrying no values at all.
  DenseColumnValues denseColumn(size_t j) const {
    if (sourceOf(j) < 0) return {};
    if (denseChannels != nullptr) {
      std::int32_t which = denseChannels[j];
      if (which < 0)
        return denseCodes == nullptr
          ? DenseColumnValues{}
          : DenseColumnValues(denseCodes +
                              static_cast<size_t>(~which) * numRows);
      return denseValues == nullptr
        ? DenseColumnValues{}
        : DenseColumnValues(denseValues +
                            static_cast<size_t>(which) * numRows);
    }
    if (denseValues == nullptr) return {};
    return DenseColumnValues(denseValues +
                             static_cast<size_t>(sourceOf(j)) * numRows);
  }

  /// Whether the view is a plain column-major dense block every consumer can
  /// index as denseValues + j * numRows: values present, no CSC storage, and
  /// either no map or the identity one. A MAPPED dense view fails this - its
  /// columns need not sit at their own index - which is exactly why the
  /// mutation entrances test the block rather than merely the absence of CSC
  /// values.
  bool isDenseBlock() const {
    if (denseValues == nullptr || denseChannels != nullptr) return false;
    return isDenseColumnar();
  }

  /// The weaker question the entrances that consume a view COLUMN BY COLUMN
  /// ask: every column dense-backed, no CSC storage, no reordering map -
  /// whichever channel each column's values sit in. isDenseBlock is the
  /// stricter one, and only the kernels that index denseValues as a single
  /// block may ask it.
  bool isDenseColumnar() const {
    if (cscColumnPointers != nullptr || cscRowIndices != nullptr ||
        cscValues != nullptr)
      return false;
    for (size_t j = 0; columnSources != nullptr && j < numColumns; ++j)
      if (columnSources[j] != static_cast<std::int32_t>(j)) return false;
    return true;
  }
};

// Bridge entry points longjmp out of Rf_error past every destructor, so no
// view field may own storage.
static_assert(std::is_trivially_destructible_v<PredictorSource>,
              "PredictorSource must not own storage: Rf_error skips its dtor");

/// The dense spelling of a view: a plain column-major block, no map.
inline PredictorSource densePredictorSource(
    const double* values, size_t numRows, size_t numColumns,
    const ColumnKind* columnTypes = nullptr,
    const std::uint32_t* categoryCounts = nullptr) {
  PredictorSource source;
  source.numRows = numRows;
  source.numColumns = numColumns;
  source.denseValues = values;
  source.columnTypes = columnTypes;
  source.categoryCounts = categoryCounts;
  return source;
}

/// The view a sampler constructor builds from: the host's borrowed source
/// carrying the constructor's own row and column counts, plus - when the host
/// supplied no map - the constructor's transient dense block as the values a
/// null map reads.
inline PredictorSource creationPredictorSource(const PredictorSource& source,
                                               const double* x, size_t numRows,
                                               size_t numColumns) {
  PredictorSource view = source;
  view.numRows = numRows;
  view.numColumns = numColumns;
  // a host that split its dense storage across the two channels addresses
  // both through denseChannels, so the constructor's block is already the
  // double half of it rather than a replacement for the whole
  if (!view.isMapped() && !view.hasSplitDenseChannels()) view.denseValues = x;
  return view;
}

/// SparseColumnData's shape over RAW values: the same fixed pattern (bits,
/// wordRanks) and O(1) at(i), holding the borrowed nonzero doubles of one CSC
/// column and the double its implicit rows read. No cut grid and no
/// quantization, so nothing here touches a draw - it is the read side of a
/// replay over a caller's sparse argument.
///
/// Built per call and never cached: a consumer reads the source it was handed,
/// so no store owns one and no mutation can leave one stale. nzValues borrows
/// the CSC values of its column, which are in ascending row order, so the rank
/// indexes the pattern rather than the values and duplicate values are no
/// different from distinct ones.
struct SparseRawColumn {
  std::vector<std::uint64_t> bits;       // ceil(n / 64) words
  std::vector<std::uint32_t> wordRanks;  // nonzeros before each word
  const double* nzValues = nullptr;      // borrowed, ascending-row order
  double implicitValue = 0.0;

  double at(size_t i) const {
    std::uint64_t word = bits[i >> 6];
    std::uint64_t bit = std::uint64_t{1} << (i & 63u);
    if ((word & bit) == 0) return implicitValue;
    return nzValues[wordRanks[i >> 6] +
                    static_cast<size_t>(countBits(word & (bit - 1u)))];
  }

  /// Lay the pattern of one CSC column's \p numNonzero ascending \p rows over
  /// \p numRows rows; \p values is borrowed for the reader's lifetime.
  void build(const int* rows, const double* values, size_t numNonzero,
             size_t numRows, double implicit) {
    size_t numWords = (numRows + 63) / 64;
    bits.assign(numWords, 0);
    wordRanks.assign(numWords, 0);
    nzValues = values;
    implicitValue = implicit;
    for (size_t k = 0; k < numNonzero; ++k) {
      size_t row = static_cast<size_t>(rows[k]);
      bits[row >> 6] |= std::uint64_t{1} << (row & 63u);
    }
    std::uint32_t runningRank = 0;
    for (size_t w = 0; w < numWords; ++w) {
      wordRanks[w] = runningRank;
      runningRank += static_cast<std::uint32_t>(countBits(bits[w]));
    }
  }
};

/// The reader a dense column-major block hands the flat replay: a bare
/// pointer at a column's first row, so at(row) is one indexed load.
struct DenseColumnReader {
  const double* values;

  double at(size_t row) const { return values[row]; }
};

/// The same for a column of a CSC-backed source: the rank lookup.
struct SparseColumnReader {
  const SparseRawColumn* column;

  double at(size_t row) const { return column->at(row); }
};

/// A borrowed dense column-major block in the Columns shape the flat replay
/// reads predictors through: column(j) yields a reader over store column j.
/// Every raw read in a replay - the routing and the leaf covariate loads,
/// which index by the store column - goes through column(), so a source that
/// maps store columns onto other storage substitutes here without a second
/// code path.
struct DenseColumns {
  const double* values;
  size_t numRows;
  DenseColumnReader column(size_t j) const {
    return DenseColumnReader{values + j * numRows};
  }
};

/// What a borrowed view hands the flat replay for a column: its dense slice,
/// in whichever channel holds it, or else its CSC entries. withColumnCells()
/// reads either as it is stored, so level codes route a row as the same values
/// laid out as doubles would.
struct PredictorSourceColumnReader {
  DenseColumnValues dense;
  const SparseRawColumn* sparse;
};

/// A borrowed PredictorSource in the Columns shape the flat replay reads
/// predictors through, so a sparse or mixed test set routes rows without a
/// dense n x p materialization. column(j) answers for STORE column j, which is
/// what the routing hoist and the leaf-covariate loads both index by.
///
/// A CSC-backed column's implicit rows read as ColumnStore::sourceImplicitValue
/// has them, \p storeTypes standing for the store's types; a null \p storeTypes
/// means all-ordinal. A dense-backed column's slice is whichever channel holds
/// it, so a view whose host split its dense storage across the two replays off
/// the codes rather than off a block built to hold them widened. Everything is
/// built in the constructor and freed with the object: the rank bitmaps cost
/// O(numRows / 64) words per CSC-backed column against the O(numRows) doubles a
/// densification would cost, and the values themselves stay borrowed.
struct PredictorSourceColumns {
  PredictorSourceColumns(const PredictorSource& source,
                         const ColumnKind* storeTypes) {
    size_t numRows = source.numRows;
    size_t numColumns = source.numColumns;
    // sized once, before any reader points into it, so no build reallocates;
    // an all-dense source allocates no column storage at all
    size_t numSparse = 0;
    for (size_t j = 0; j < numColumns; ++j)
      if (source.sourceOf(j) < 0) ++numSparse;
    sparseColumns_.resize(numSparse);
    readers_.resize(numColumns);
    numSparse = 0;
    for (size_t j = 0; j < numColumns; ++j) {
      std::int32_t which = source.sourceOf(j);
      if (which >= 0) {
        readers_[j] = { source.denseColumn(j), nullptr };
        continue;
      }
      size_t column = static_cast<size_t>(~which);
      int begin = source.cscColumnPointers[column];
      int end = source.cscColumnPointers[column + 1];
      bool categorical =
        storeTypes != nullptr && kindSplitsBySubset(storeTypes[j]);
      sparseColumns_[numSparse].build(
        source.cscRowIndices + begin, source.cscValues + begin,
        static_cast<size_t>(end - begin), numRows,
        categorical ? static_cast<double>(source.referenceCodeOf(j)) : 0.0);
      readers_[j] = { DenseColumnValues{}, &sparseColumns_[numSparse++] };
    }
  }

  PredictorSourceColumnReader column(size_t j) const { return readers_[j]; }

private:
  // one entry per CSC-backed column, packed in column order; the readers point
  // into it, so it is filled to its final size before any reader is published
  std::vector<SparseRawColumn> sparseColumns_;
  std::vector<PredictorSourceColumnReader> readers_;
};

/// One row set's code storage over the store's shared cut grid: the packed
/// dense codes and their per-column starts, the rank storage of the sparse
/// columns, and the per-column source descriptors. Instantiated train and test
/// on ColumnStore; the grid-dependent operations that fill a block are
/// ColumnStore methods parameterized by the block and its row count.
struct CodeBlock {
  // packed dense codes; per-column starts in codeOffsets (j * numRows for
  // dense-matrix builds, packed among densified columns for CSC builds, unused
  // for rank-stored columns)
  std::vector<xint_t> codes;
  std::vector<size_t> codeOffsets;
  std::vector<SparseColumnData> sparseColumns;
  // per column, where its codes live and what re-quantization reads: the
  // storage kind, the rank slot into sparseColumns, the owned dense raw of a
  // mixed build, the retained CSC slice, a categorical column's host-declared
  // level count K, and a CSC-backed categorical column's reference-level code.
  // The declared count carries the levels no training row happens to observe,
  // which no scan of the codes can recover; a CSC categorical column stores
  // only its non-reference entries, so its implicit rows' code is the reference
  // level's own level-order index, not the storage's structural zero.
  std::vector<ColumnSource> sources;

  /// Whether column j quantizes from a borrowed CSC slice (every column of an
  /// all-CSC build, the sparse-source columns of a mixed one).
  bool columnIsCscBacked(size_t j) const { return sources[j].isCscBacked(); }

  bool columnIsSparse(size_t j) const {
    return sources[j].kind == ColumnSourceKind::cscRank;
  }
  const SparseColumnData& sparseColumn(size_t j) const {
    return sparseColumns[static_cast<size_t>(sources[j].rankSlot)];
  }

  /// Dense-stored columns only; rank columns have no contiguous codes. A rank
  /// column's codeOffsets entry is never assigned past the build's zero fill,
  /// so this would silently hand back whichever dense column starts at zero -
  /// or null, an all-rank block holding no codes at all. Every caller must
  /// have tested columnIsSparse; the assert is debug-only (R's build defines
  /// NDEBUG), so the descent and partition paths pay nothing for it.
  const xint_t* column(size_t j) const {
    assert(!columnIsSparse(j));
    return codes.data() + codeOffsets[j];
  }

  /// Storage-aware single-code access (tree descent, restore validation),
  /// reading only the columns a rule visits rather than materializing a row.
  xint_t codeAt(size_t j, size_t i) const {
    BARTCORE_COUNT_PATH(CodeBlock, Path::codeLookedUp);
    return columnIsSparse(j) ? sparseColumn(j).at(i)
                             : codes[codeOffsets[j] + i];
  }

  /// Whether column j holds more than one code over the block's \p numRows
  /// rows, the reserved code of a missing value being one like any other.
  bool columnVaries(size_t j, size_t numRows) const {
    const auto varies = [](const xint_t* first, const xint_t* last,
                           xint_t code) {
      return std::any_of(first, last, [code](xint_t c) { return c != code; });
    };
    if (numRows == 0) return false;
    if (!columnIsSparse(j)) {
      const xint_t* held = column(j);
      return varies(held, held + numRows, held[0]);
    }
    const SparseColumnData& sparse(sparseColumn(j));
    const std::vector<xint_t>& stored(sparse.nzCodes);
    return varies(stored.data(), stored.data() + stored.size(),
                  stored.size() < numRows ? sparse.zeroCode : stored[0]);
  }

  /// Sets the bit in \p levels of each of column j's \p numLevels levels that
  /// one of the block's \p numRows rows holds.
  void markLevels(size_t j, size_t numRows, std::uint32_t numLevels,
                  std::uint64_t* levels) const {
    // the reserved codes of a missing value lie past the levels
    const auto mark = [&](xint_t code) {
      if (code < numLevels) maskSetBit(levels, code);
    };
    if (!columnIsSparse(j)) {
      const xint_t* held = column(j);
      std::for_each(held, held + numRows, mark);
      return;
    }
    const SparseColumnData& sparse(sparseColumn(j));
    std::for_each(sparse.nzCodes.begin(), sparse.nzCodes.end(), mark);
    if (sparse.nzCodes.size() < numRows) mark(sparse.zeroCode);
  }
};

/// Process-wide test knob for the test-store build, set only between calls: a
/// one-shot allocation failure the next ColumnStore::buildTest throws on
/// entry, so the handling of a failed build is reached without exhausting
/// memory.
struct TestStoreHooks {
  std::atomic<bool> failNextBuild{false};
};
inline TestStoreHooks& testStoreHooks() {
  static TestStoreHooks hooks;
  return hooks;
}

/// Classic dense column store: borrowed column-major doubles quantized once
/// into per-column integer codes against per-column cut points, either
/// uniformly spaced over the column's range or at unique-value midpoints
/// (quantile mode). A grid holds each point once, so a column whose values
/// cannot supply the count asked for holds fewer, and re-deriving a grid for
/// new values may change its count: the caller moves the trees' split
/// indices onto it. A
/// categorical column has no cut grid at all - numCuts 0, cutPoints empty,
/// its (fixed) category count in categoryCounts, and codes the values
/// themselves.
struct ColumnStore {
  // Move-only: a denseResident source points into this store's own
  // ownedDenseValues/ownedTestValues, so a copy would leave the duplicate's
  // sources aliasing the original's buffers. Moves keep the heap buffers at
  // their addresses, which is all a cached slice needs, and are all production
  // performs (the builders hand a finished store to the sampler).
  ColumnStore() = default;
  ColumnStore(const ColumnStore&) = delete;
  ColumnStore& operator=(const ColumnStore&) = delete;
  ColumnStore(ColumnStore&&) = default;
  ColumnStore& operator=(ColumnStore&&) = default;

  size_t numObservations = 0;
  size_t numPredictors = 0;
  bool useQuantiles = false;
  // The nonzero fraction in force for this store, sparseDensityThreshold
  // unless a caller moved it (SamplerOptions::sparseDensityThreshold). Set
  // BEFORE build: it decides each CSC-backed column's hot layout once and a
  // later change would not relayout anything. Copies with the store, so a
  // view built from a parent keeps the parent's choice.
  double sparseDensityCutoff = sparseDensityThreshold;
  // Provenance: built from a parent store (buildFromParent). Refusal
  // decisions read the capability predicate hasRequantizeSource.
  bool isView = false;

  std::vector<ColumnKind> types;
  // the training rows' codes over this store's cut grid
  CodeBlock train;
  bool builtFromCsc = false;
  bool hasSparse = false;
  std::vector<std::vector<double>> cutPoints;
  std::vector<std::uint32_t> numCuts;
  // per column, empty where the cut points are equally likely, else
  // numCuts[j] + 1 strictly increasing finite values whose successive
  // differences are the cut points' relative weights, cut k weighing
  // cutMass[j][k + 1] - cutMass[j][k]. Any increasing sequence with those
  // differences serves; the default rule stores its distinct values, so each
  // weight and each span's sum is one exact difference that never rounds to
  // zero. Written only with the grid it belongs to, and saved and restored
  // with it wherever a grid is.
  std::vector<std::vector<double>> cutMass;
  // per column, the level count K of a FACTOR column (either kind), 0 for a
  // numeric one. Fixed once built: every mask tier, every reserved missing
  // code and every category histogram width derives from it, so it is the one
  // channel that says how many levels a column has - numCuts answers only how
  // many cut points it has.
  std::vector<std::uint32_t> categoryCounts;
  // per column, the cut count asked for at build or by a whole-data
  // replacement (DataReplacement::maxNumCuts): every
  // derivation of a numeric column's grid (build, setData, a refresh) counts
  // from it, whatever grid the column held before, so a grid set longer or
  // derived shorter than the request leaves nothing behind once it is
  // replaced. numCuts[j] is at most this for a derived grid.
  std::vector<std::uint32_t> requestedNumCuts;
  // per column, whether it can hold a missing value: raised by the first
  // missing training value the store is given in it, at build or by any later
  // write, and never lowered while the store lives, whatever the column holds
  // afterwards. Every writer after the build ORs into it for that reason: a
  // rule's missing direction is kept only while its column's flag is up, so a
  // flag that followed the content would lose directions the trees hold.
  // Gates the extra missing-direction draw in rules, the row test that sends a
  // missing row left and the root's row order (rowtest.hpp).
  // INVARIANT: a column flagged 0 has never held a missing value, consumes no
  // missing-direction draw from the rng and takes the plain row test,
  // so missingness support costs an NA-free column neither a draw nor a
  // branch of its own.
  std::vector<std::uint8_t> hasMissing;
  // per column, whether its training rows have held more than one code at a
  // time since they were given: judged by a build, a view's gather or setData
  // on the rows it takes, raised by the host's record of those rows
  // (SamplerOptions::varied, DataReplacement::varied), and only raised by every
  // later write. While it is down every row has one code, so each rule on the
  // column sends all rows one way, and no tree may split on it
  // (Tree::variableAvailable). It does not follow the content down: where a
  // column is drawn given the trees, the trees' prior must not depend on the
  // values it holds.
  std::vector<std::uint8_t> hasVaried;
  // per factor column, maskWordsForCount words with a bit set for each level
  // its training rows have held since they were given, empty for a numeric
  // column: judged, recorded by the caller (SamplerOptions::levelsSeen,
  // DataReplacement::levelsSeen) and only raised as hasVaried is, and for the
  // same reasons. A split that parts none of these levels sends every row one
  // way, so no tree draws one: a subset rule sends an unseen level left
  // (Tree::reachableCategories), and an ordered factor's cuts are narrowed to
  // the levels seen (narrowToLevelsSeen). One of a single level and missing
  // values has the bit of a neighbor too (markNeighborBesideMissing).
  std::vector<std::vector<std::uint64_t>> levelsSeen;
  // categorical tier flag, fixed once category counts are (they never change
  // after build): pooled columns (> 63 levels) need the per-tree mask pool
  // and the flattened format's mask side channel; narrower masks are inline
  bool hasPooledCategorical = false;

  /// The mechanic axis: whether column j's rules partition by a subset mask
  /// over its category codes rather than by a threshold on their order. Every
  /// rule, scan, mask and replay site branches on this rather than on the
  /// kind, so a kind that splits by threshold needs no site of its own.
  bool splitsBySubset(size_t j) const { return kindSplitsBySubset(types[j]); }
  bool splitsByThreshold(size_t j) const { return !splitsBySubset(j); }

  /// Whether column j's cut points carry weights (cutMass).
  bool cutsWeighted(size_t j) const { return !cutMass[j].empty(); }

  /// The summed weight of cut positions [a, b] of column j, the count when
  /// its cuts are equally likely. Requires a <= b.
  double cutIntervalMass(size_t j, int32_t a, int32_t b) const {
    if (cutMass[j].empty()) return static_cast<double>(b - a + 1);
    return cutMass[j][static_cast<size_t>(b) + 1] -
           cutMass[j][static_cast<size_t>(a)];
  }

  /// The weight of cut position k of weighted column j.
  double cutWeight(size_t j, int32_t k) const {
    return cutMass[j][static_cast<size_t>(k) + 1] -
           cutMass[j][static_cast<size_t>(k)];
  }

  /// The position in [a, b] of weighted column j whose span of cutMass holds
  /// \p target, for a target in [cutMass[j][a], cutMass[j][b + 1]); a target
  /// rounded onto either end stays inside [a, b].
  int32_t cutAtMass(size_t j, int32_t a, int32_t b, double target) const {
    const double* mass = cutMass[j].data();
    const double* hit = std::upper_bound(mass + a + 1, mass + b + 1, target);
    return static_cast<int32_t>(hit - mass) - 1;
  }

  /// Narrows [*left, *right], cut positions of column \p j, on an ordered
  /// factor to those with a level seen on either side of them among the levels
  /// *left to *right + 1, which the interval parts; to none where fewer than
  /// two were. A position between two such levels stays whether or not the
  /// levels beside it were seen: like a wide gap in a numeric column, the gap
  /// is likelier for the levels it spans.
  void narrowToLevelsSeen(size_t j, std::int32_t* left,
                          std::int32_t* right) const {
    // the one cut of a one-level factor has no level above it to look at
    if (types[j] != ColumnKind::orderedFactor || categoryCounts[j] < 2) return;
    // position k parts level k from level k + 1
    const std::uint64_t* seen = levelsSeen[j].data();
    while (*left <= *right &&
           !maskTestBit(seen, static_cast<std::uint32_t>(*left)))
      ++*left;
    while (*left <= *right &&
           !maskTestBit(seen, static_cast<std::uint32_t>(*right + 1)))
      --*right;
  }

  /// The semantic axis, where the two factor kinds behave alike: their cells
  /// are level codes of a fixed table rather than measurements, so their grid
  /// follows the level count rather than the values and a value outside the
  /// table is malformed rather than merely extreme.
  bool isFactor(size_t j) const { return types[j] != ColumnKind::numeric; }

  /// Whether column j's rules store pool offsets instead of inline masks
  /// (more than 63 categories, so the mask spans more than one word).
  bool columnIsPooled(size_t j) const {
    return splitsBySubset(j) && maskWordsForCount(categoryCounts[j]) > 1;
  }

  /// The categories of inline subset-splitting column \p j that a split can
  /// part, as a rule's mask: the levels seen, and the missing position where
  /// the column can hold a missing value.
  std::uint64_t inlineCategories(size_t j) const {
    return levelsSeen[j][0] |
           (hasMissing[j] != 0 ? std::uint64_t{1} << naCategory : 0);
  }

  void refreshCategoricalTiers() {
    hasPooledCategorical = false;
    for (size_t j = 0; j < numPredictors; ++j)
      if (columnIsPooled(j)) hasPooledCategorical = true;
  }

  size_t numTestObservations = 0;
  // Owned copy of the REAL-VALUED dense-backed test columns, column-major and
  // packed per predictor over the columns it serves, taken at buildTest; each
  // denseResident test source points into it. A FACTOR test column keeps only
  // its codes: its cells are level codes, its grid follows the training level
  // table rather than its values, so it never re-quantizes, and rawTestColumn
  // reads a leaf covariate among them back from the codes. The engine borrows
  // no test matrix either way: cut changes re-quantize a numeric test column
  // from this copy, and rawTestColumn serves it to leaf models. Views hold none
  // (they gather test-subset columns below).
  std::vector<double> ownedTestValues;
  // The test rows' codes over this store's cut grid (types, numCuts,
  // cutPoints), the training-side layout mirrored for the test rows. Views
  // hold dense codes only (every test.sources entry denseCallSupplied).
  CodeBlock test;
  // Owned raw of a mixed/CSC test build (the test store owns its raw, so no
  // borrowed pointer survives the build): ownedTestCscValues/ownedTestCscRows
  // pack every CSC-backed test column's nonzeros, which each test.sources entry's
  // slice points into. A dense-backed column's entry instead borrows into
  // ownedTestValues via residentRaw, and a CSC-backed categorical column's
  // entry carries the reference level's code. Both owned CSC buffers are empty
  // on the dense buildTest path and on views.
  std::vector<double> ownedTestCscValues;
  std::vector<int> ownedTestCscRows;
  // borrowed; added to recorded test fits. buildTest leaves it and
  // testOffsetFollows alone (the caller keeps the lengths consistent),
  // resetTestStorage clears both.
  const double* testOffset = nullptr;
  // Whether the test rows are the training rows some number of times over,
  // test row i being training row i % numObservations with values changed, and
  // take their offset from them: testOffset is then what each test row's
  // offset has over its training row's, null for nothing.
  bool testOffsetFollows = false;
  // The forests' bases at the test rows, by forest, one past the end having
  // none; a coupling with amplitudes combines its test fits by them. Kept over
  // a new build of the test rows and cleared as testOffset is.
  std::vector<TestBasis> testBases;

  // Owned raw values of designated columns. build gathers a sampler's leaf
  // covariates (or a data handle's declared columns) so rawColumn serves owned
  // memory after the build borrow releases; buildFromParent gathers a view's
  // leaf covariates from its parent, and a leaf over the view standardizes
  // them over the view's own rows, as a sampler created on those rows would.
  std::vector<size_t> gatheredRawColumns;
  std::vector<double> gatheredRawValues;      // column-major, numObservations x q
  // A view's test-side twin, over the same columns. Empty on a store that
  // buildTest gave its test rows, whose block serves each column itself.
  std::vector<double> gatheredRawTestValues;  // column-major, numTestObservations x q

  // Owned dense block of a mixed build, holding its REAL-VALUED dense-backed
  // columns and packed per predictor over the columns it serves; every
  // denseResident train source points into it. The store owns its raw on both
  // sides: the host assembles the block transiently and the build copies it,
  // so a mutation writes the new values through residentRaw and every later
  // reader - setCutPoints, state restore, a linear leaf's regather - sees
  // the live column rather than the creation-time one. A FACTOR column keeps
  // no slice: its cells are level codes the codes already carry, its grid
  // follows the level table rather than its values so it never re-quantizes,
  // and rawColumn reads a leaf covariate among them back from the codes. Empty
  // on dense builds and views.
  std::vector<double> ownedDenseValues;

  // Owned re-quantize sources for CSC-backed columns after mutation. A column
  // keeps its build-time borrowed slice (R's dgCMatrix i/x slots) until first
  // mutated; setPredictor/updatePredictor writes the new nonzeros here and
  // repoints train.sources[j].slice at them, since the borrow no longer
  // reflects the live values (setCutPoints and state restore re-quantize from
  // the slice). Sized numPredictors on a CSC/mixed build, empty on dense
  // builds and views; ownedCsc*[j] stay empty and cscColumnOwned[j] false
  // until column j is first mutated.
  std::vector<std::vector<int>> ownedCscRows;
  std::vector<std::vector<double>> ownedCscValues;
  std::vector<std::uint8_t> cscColumnOwned;

  /// The slot column j occupies in the gathered-raw buffers, or -1 when it is
  /// not gathered. Few columns are gathered (leaf covariates), so a scan.
  std::int32_t gatheredSlotForColumn(size_t j) const {
    for (size_t k = 0; k < gatheredRawColumns.size(); ++k)
      if (gatheredRawColumns[k] == j) return static_cast<std::int32_t>(k);
    return -1;
  }

  /// Whether column j quantizes from a borrowed CSC slice (every column of
  /// an all-CSC build, the sparse-source columns of a mixed one).
  bool columnIsCscBacked(size_t j) const {
    return train.columnIsCscBacked(j);
  }

  /// Whether any re-quantize source survives the build: retained CSC slices,
  /// the owned dense block, or a caller-supplied x. A view gathers codes from
  /// its parent and retains none, so every mutation of the predictors, cut
  /// installation and state restore are refused on it.
  bool hasRequantizeSource() const { return !isView; }

  /// Column j's raw values for a re-quantize, given the call-time predictor
  /// matrix x (which the caller supplies for the build's duration): the mixed
  /// build's owned dense slice, x's column for a dense build, null for
  /// CSC-backed columns (which re-quantize from their retained slices instead)
  /// and for factor columns, which never re-quantize at all - their grid
  /// follows the level table, fixed at build.
  const double* rawColumnForRequantize(size_t j, const double* x) const {
    if (isFactor(j)) return nullptr;
    if (train.sources[j].isCscBacked()) return nullptr;
    if (train.sources[j].kind == ColumnSourceKind::denseResident)
      return train.sources[j].residentRaw;
    return x != nullptr ? x + j * numObservations : nullptr;
  }

  /// Whether rawColumn and rawTestColumn serve column j, which they do however
  /// it is stored but for a numeric column of a dense build or of a view that
  /// was not gathered: those keep no raw.
  bool servesRawColumn(size_t j) const {
    return gatheredSlotForColumn(j) >= 0 || isFactor(j) ||
           train.sources[j].kind == ColumnSourceKind::denseResident ||
           train.columnIsCscBacked(j);
  }

  /// The training values of column j, which servesRawColumn, as contiguous
  /// doubles: the store's own copy where it holds one, else \p scratch, filled
  /// from the column's stored entries or its level codes. Good until the column
  /// or \p scratch changes.
  const double* rawColumn(size_t j, std::vector<double>& scratch) const {
    const double* held = heldRawColumn(j);
    return held != nullptr ? held
                           : layOutRaw(train, numObservations, j, scratch);
  }

  /// The same of the test rows, of which there is at least one.
  const double* rawTestColumn(size_t j, std::vector<double>& scratch) const {
    std::int32_t slot =
      gatheredRawTestValues.empty() ? -1 : gatheredSlotForColumn(j);
    if (slot >= 0)
      return gatheredRawTestValues.data() +
             static_cast<size_t>(slot) * numTestObservations;
    const ColumnSource& source = test.sources[j];
    return source.kind == ColumnSourceKind::denseResident
      ? source.residentRaw
      : layOutRaw(test, numTestObservations, j, scratch);
  }

  /// Calls set(i, value) for the training values rawColumn reads of column j,
  /// allocating nothing. Every row is set, a row of a CSC column that has an
  /// entry twice, the entry last.
  template <typename Set>
  void forEachRawValue(size_t j, const Set& set) const {
    const double* held = heldRawColumn(j);
    if (held == nullptr) {
      forEachUnheldValue(train, numObservations, j, set);
      return;
    }
    for (size_t i = 0; i < numObservations; ++i) set(i, held[i]);
  }

  /// The store's own copy of column j's training values, or null where it
  /// keeps their CSC entries or their level codes instead.
  const double* heldRawColumn(size_t j) const {
    std::int32_t slot = gatheredSlotForColumn(j);
    if (slot >= 0)
      return gatheredRawValues.data() +
             static_cast<size_t>(slot) * numObservations;
    const ColumnSource& source = train.sources[j];
    return source.kind == ColumnSourceKind::denseResident ? source.residentRaw
                                                          : nullptr;
  }

  /// forEachRawValue for a column \p block, whose rows number \p numRows, holds
  /// as CSC entries or level codes.
  template <typename Set>
  void forEachUnheldValue(const CodeBlock& block, size_t numRows, size_t j,
                          const Set& set) const {
    if (!isFactor(j)) {
      assert(block.columnIsCscBacked(j));
      forEachCscValue(block.sources[j].slice, 0.0, numRows, set);
      return;
    }
    const double missing = std::numeric_limits<double>::quiet_NaN();
    const xint_t missingCode = codeFor(j, missing);
    for (size_t i = 0; i < numRows; ++i) {
      xint_t code = block.codeAt(j, i);
      set(i, code == missingCode ? missing : static_cast<double>(code));
    }
  }

  /// Calls set(i, value) for the \p numRows values of a CSC column: with
  /// \p implicitValue at every row, then with each of \p slice's entries.
  template <typename Set>
  static void forEachCscValue(const CscColumnSlice& slice, double implicitValue,
                              size_t numRows, const Set& set) {
    for (size_t i = 0; i < numRows; ++i) set(i, implicitValue);
    for (size_t k = 0; k < slice.numNonzero; ++k)
      set(static_cast<size_t>(slice.rows[k]), slice.values[k]);
  }

  /// \p scratch as the values forEachUnheldValue reads.
  const double* layOutRaw(const CodeBlock& block, size_t numRows, size_t j,
                          std::vector<double>& scratch) const {
    scratch.resize(numRows);
    forEachUnheldValue(block, numRows, j,
                       [&](size_t i, double value) { scratch[i] = value; });
    return scratch.data();
  }

  // Ordinal codes are k such that cutPoints[k - 1] < value <= cutPoints[k],
  // with value > all cuts mapping to numCuts (always right of any split);
  // categorical codes are the values themselves. Missing values take the
  // reserved codes.
  xint_t codeFor(size_t variable, double value) const {
    if (splitsBySubset(variable))
      return isNA(value) ? missingCategoryCode(categoryCounts[variable])
                         : static_cast<xint_t>(value);
    if (isNA(value)) return naCode;
    return static_cast<xint_t>(
      countCutsBelow(cutPoints[variable].data(), numCuts[variable], value));
  }

  /// A factor value of either kind is representable when it is an integral
  /// code of an existing level or missing; the level count is fixed once
  /// built.
  bool categoricalValueIsValid(size_t variable, double value) const {
    if (isNA(value)) return true;
    return value >= 0.0 &&
           value < static_cast<double>(categoryCounts[variable]) &&
           value == static_cast<double>(static_cast<xint_t>(value));
  }

  /// Quantile-mode support: sorted unique finite values of a column and the
  /// number of cuts they induce, their midpoints capped at the maxCuts the
  /// collector is given, the count asked for.
  struct QuantileGrid {
    std::vector<double> sortedUnique;
    std::uint32_t inducedNumCuts = 0;
  };

  void finishQuantileGrid(QuantileGrid& grid, std::uint32_t maxCuts) const {
    std::sort(grid.sortedUnique.begin(), grid.sortedUnique.end());
    grid.sortedUnique.erase(
      std::unique(grid.sortedUnique.begin(), grid.sortedUnique.end()),
      grid.sortedUnique.end());

    size_t numUnique = grid.sortedUnique.size();
    if (numUnique <= 1) {
      // A constant or fully missing column induces no interior split, but a
      // column with no cut at all is a state neither the store's own validator
      // nor its consumers admit; one degenerate cut at the observed value is
      // what a uniform grid places over the same column, and it splits
      // nothing for the same reason.
      grid.inducedNumCuts = 1;
    } else if (numUnique <= static_cast<size_t>(maxCuts) + 1) {
      grid.inducedNumCuts = static_cast<std::uint32_t>(numUnique - 1);
    } else {
      grid.inducedNumCuts = maxCuts;
    }
  }

  /// Both collectors push value + 0.0, which turns -0 into +0 and leaves
  /// every other double alone: a stored -0 is absent from a CSC pattern, so
  /// without it a degenerate grid over signed zeros would keep a sign bit
  /// that depends on the column's storage.
  QuantileGrid quantileGridForColumn(const double* values,
                                     std::uint32_t maxCuts) const {
    QuantileGrid grid;
    grid.sortedUnique.reserve(numObservations);
    // NaN would break the sort's ordering, and an infinite value would put an
    // infinite or NaN midpoint on the grid; the grid is over finite values,
    // and an infinite one codes past an end cut, as on the uniform grid
    for (size_t i = 0; i < numObservations; ++i)
      if (std::isfinite(values[i])) grid.sortedUnique.push_back(values[i] + 0.0);
    finishQuantileGrid(grid, maxCuts);
    return grid;
  }

  /// The quantile grid over a CSC column's logical values: the finite
  /// observed \p numNonzero entries of \p values plus a single zero when
  /// \p implicitPresent, the same value set the dense collector sees over
  /// the materialized column, so the induced grid is identical. Numeric
  /// columns only, whose implicit rows read zero.
  QuantileGrid quantileGridForEntries(const double* values, size_t numNonzero,
                                      bool implicitPresent,
                                      std::uint32_t maxCuts) const {
    QuantileGrid grid;
    grid.sortedUnique.reserve(numNonzero + 1);
    if (implicitPresent) grid.sortedUnique.push_back(0.0);
    for (size_t k = 0; k < numNonzero; ++k)
      if (std::isfinite(values[k])) grid.sortedUnique.push_back(values[k] + 0.0);
    finishQuantileGrid(grid, maxCuts);
    return grid;
  }

  QuantileGrid quantileGridForCscColumn(size_t j, std::uint32_t maxCuts) const {
    const CscColumnSlice& slice = train.sources[j].slice;
    return quantileGridForEntries(slice.values, slice.numNonzero,
                                  slice.numNonzero < numObservations, maxCuts);
  }

  /// Fills column j's numCuts[j] cuts from the grid's M midpoints, midpoint i
  /// lying between sorted distinct values i and i + 1: cut k is midpoint
  /// floor((2k + 1) M / (2c)) for c = numCuts[j], the center of the k-th of c
  /// equal shares of the midpoints. The cuts ascend and leave at most
  /// floor(M / (2c)) + 1 distinct values beyond either end cut; at c == M they
  /// are every midpoint in order. Where the midpoint of two neighboring
  /// values is not strictly below the upper one and at least the lower (two
  /// adjacent doubles, or a sum that overflows), the cut is the lower value,
  /// which a row at it does not exceed, so each gap keeps a cut separating
  /// its two values and the cuts strictly ascend. Requires c <= M, which the
  /// induced count satisfies.
  void fillCutsFromQuantileGrid(size_t j, const QuantileGrid& grid) {
    cutPoints[j].resize(numCuts[j]);
    if (grid.sortedUnique.size() < 2) {  // degenerate: no midpoint to take
      double value = grid.sortedUnique.empty() ? 0.0 : grid.sortedUnique[0];
      std::fill(cutPoints[j].begin(), cutPoints[j].end(), value);
      dropRepeatedCuts(j);
      return;
    }
    // 64 bits hold (2k + 1) M: a count is at most maxNumCutsRepresentable, so
    // 2k + 1 is under 2^17 and the product overflows only past 2^47 midpoints
    const std::uint64_t numMidpoints = grid.sortedUnique.size() - 1;
    const std::uint64_t twiceCount = 2 * static_cast<std::uint64_t>(numCuts[j]);
    for (std::uint32_t k = 0; k < numCuts[j]; ++k) {
      size_t index = static_cast<size_t>(
        (2 * static_cast<std::uint64_t>(k) + 1) * numMidpoints / twiceCount);
      double lower = grid.sortedUnique[index];
      double upper = grid.sortedUnique[index + 1];
      double midpoint = 0.5 * (lower + upper);
      cutPoints[j][k] = midpoint >= lower && midpoint < upper ? midpoint : lower;
    }
    dropRepeatedCuts(j);
  }

  /// Drops the equal neighbors of column j's ascending grid and sets
  /// numCuts[j] to what is left, so the grid holds each point once.
  void dropRepeatedCuts(size_t j) {
    std::vector<double>& cuts = cutPoints[j];
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    numCuts[j] = static_cast<std::uint32_t>(cuts.size());
  }

  /// An ordered factor's grid: K - 1 cuts at the midpoints between
  /// consecutive DECLARED level codes, so every adjacent level pair is
  /// separable, each distinct threshold occupies exactly one index slot (the
  /// grow prior's logCut then normalizes over the real partition set), and a
  /// level's code is its own index. The count follows the level table and
  /// not requestedNumCuts[j], which it may pass; n.cuts therefore does not
  /// apply to the column, exactly as it does not to a categorical one. Fewer
  /// than two levels admit no interior split and take the single degenerate
  /// cut a column with no cut at all cannot be. The count needs no
  /// representability clamp of its own: the level count is bounded by
  /// maxLevelsForKind before the grid is built, so K - 1 never passes
  /// maxNumCutsRepresentable.
  void fillCutsAtLevelMidpoints(size_t j) {
    std::uint32_t numLevels = categoryCounts[j];
    numCuts[j] = numLevels >= 2u ? numLevels - 1u : 1u;
    cutPoints[j].resize(numCuts[j]);
    for (std::uint32_t k = 0; k < numCuts[j]; ++k)
      cutPoints[j][k] = static_cast<double>(k) + 0.5;
  }

  /// The uniform rule's count and fill, the one place both are decided:
  /// requestedNumCuts[j] evenly spaced points inside [xMin, xMax], each kept
  /// once, so a range narrower than the points resolve holds fewer and a
  /// range of no width one point at its value. The ends are finite. A span
  /// that overflows (ends of opposite signs near DBL_MAX) takes the convex
  /// form xMin (1 - t) + xMax t, whose terms are each bounded by an end, so
  /// every point is finite; every finite span keeps the increment loop, bit
  /// for bit.
  void fillCutsOverRange(size_t j, double xMin, double xMax) {
    numCuts[j] = requestedNumCuts[j];
    cutPoints[j].resize(numCuts[j]);
    double divisor = static_cast<double>(numCuts[j] + 1);
    double span = xMax - xMin;
    double increment = span / divisor;
    if (std::isfinite(span)) {
      for (std::uint32_t k = 0; k < numCuts[j]; ++k)
        cutPoints[j][k] = xMin + static_cast<double>(k + 1) * increment;
    } else {
      for (std::uint32_t k = 0; k < numCuts[j]; ++k) {
        double t = static_cast<double>(k + 1) / divisor;
        cutPoints[j][k] = xMin * (1.0 - t) + xMax * t;
      }
    }
    dropRepeatedCuts(j);
  }

  /// The range is over the column's FINITE values, so an infinite value codes
  /// past an end cut, as on the quantile grid, instead of stretching every cut
  /// to infinity.
  void fillCutsUniformly(size_t j, const double* column) {
    double xMin = 0.0, xMax = 0.0;
    size_t i = 0;
    while (i < numObservations && !std::isfinite(column[i])) ++i;
    if (i < numObservations) {
      xMin = xMax = column[i];
      for (++i; i < numObservations; ++i) {
        if (!std::isfinite(column[i])) continue;
        if (column[i] < xMin) xMin = column[i];
        if (column[i] > xMax) xMax = column[i];
      }
    }
    fillCutsOverRange(j, xMin, xMax);
  }

  /// The dense range scan over a CSC column's logical values: implicit
  /// zeros seed the range at 0, finite stored entries fold in.
  void fillCutsUniformlyCsc(size_t j) {
    const CscColumnSlice& slice = train.sources[j].slice;
    double xMin = 0.0, xMax = 0.0;
    size_t k = 0;
    if (slice.numNonzero == numObservations) {  // no implicit zeros
      while (k < slice.numNonzero && !std::isfinite(slice.values[k])) ++k;
      if (k < slice.numNonzero) {
        xMin = xMax = slice.values[k];
        ++k;
      }
    }
    for (; k < slice.numNonzero; ++k) {
      if (!std::isfinite(slice.values[k])) continue;
      if (slice.values[k] < xMin) xMin = slice.values[k];
      if (slice.values[k] > xMax) xMax = slice.values[k];
    }
    fillCutsOverRange(j, xMin, xMax);
  }

  /// The category count a dense column's own codes imply: the largest observed
  /// code plus one, and 0 when every value is missing. invalidCategoryCount
  /// when a cell is not a representable level code - the ingestion check rides
  /// this sweep, which already reads every cell of a factor column, so no cell
  /// is read twice and no column that is not a factor pays for it.
  std::uint32_t inferredCategoryCount(const double* column) const {
    double maxValue = -1.0;
    for (size_t i = 0; i < numObservations; ++i) {
      double value = column[i];
      if (!levelCodeIsRepresentable(value)) return invalidCategoryCount;
      if (!isNA(value) && value > maxValue) maxValue = value;
    }
    return maxValue < 0.0 ? 0u : static_cast<std::uint32_t>(maxValue) + 1u;
  }

  /// The same over the int32 code channel: naDenseCode is the missing marker
  /// rather than a NaN, and the running maximum stays SIGNED so the marker
  /// cannot become the largest code and inflate K past the mask tier sized
  /// from it.
  std::uint32_t inferredCategoryCount(const std::int32_t* column) const {
    std::int32_t maxCode = -1;
    for (size_t i = 0; i < numObservations; ++i) {
      std::int32_t code = column[i];
      if (!levelCodeIsRepresentable(code)) return invalidCategoryCount;
      if (code != naDenseCode && code > maxCode) maxCode = code;
    }
    return maxCode < 0 ? 0u : static_cast<std::uint32_t>(maxCode) + 1u;
  }

  /// The same over a CSC-backed column's logical values: its retained
  /// nonzeros, plus - for a subset-splitting column only - the reference code
  /// its implicit rows read. An ordered factor's implicit rows quantize a
  /// structural zero rather than the reference, so folding the reference into
  /// its count would inflate the grid and, at the ceiling, refuse a column
  /// nothing is wrong with. The reference is an xint_t and so needs no code
  /// check of its own; a reference at the top of the type is caught by the
  /// count ceiling instead, since the count it induces is one higher.
  std::uint32_t inferredCategoryCountCsc(size_t j) const {
    const ColumnSource& source = train.sources[j];
    double maxValue =
      splitsBySubset(j) && source.slice.numNonzero < numObservations
        ? static_cast<double>(source.refCode) : -1.0;
    for (size_t k = 0; k < source.slice.numNonzero; ++k) {
      double value = source.slice.values[k];
      if (!levelCodeIsRepresentable(value)) return invalidCategoryCount;
      if (!isNA(value) && value > maxValue) maxValue = value;
    }
    return maxValue < 0.0 ? 0u : static_cast<std::uint32_t>(maxValue) + 1u;
  }

  /// Initial cut construction; sets numCuts[j] and, for a factor column,
  /// categoryCounts[j]. column supplies the dense raw values (null for
  /// CSC-backed columns, which read their retained slice). A factor column of
  /// either kind takes its (fixed) level count from the host's declared level
  /// table when it supplied one, but never below what its own codes reach - a
  /// declared count short of an observed code would strand that code past its
  /// own grid. A categorical column then keeps no cuts at all, and an ordered
  /// factor takes the midpoint grid of that level table rather than a uniform
  /// or quantile grid over its observed values (deriveNumericCuts).
  ///
  /// keepCategoryCount holds a factor column's creation-time level count
  /// against a whole-data replacement, whose new values are a new sample of
  /// the SAME factor: the level table is a property of the factor rather than
  /// of the sample, so re-deriving it from the replacement would make K
  /// depend on call history.
  ///
  /// False refuses the column: some cell of a factor column is not a
  /// representable level code. keepCategoryCount takes the count as already
  /// checked, since it was checked when the column was built.
  bool buildCutsForColumn(size_t j, DenseColumnValues column,
                          bool keepCategoryCount = false) {
    if (isFactor(j) && !keepCategoryCount) {
      std::uint32_t inferred = columnIsCscBacked(j)
        ? inferredCategoryCountCsc(j)
        : (column.isCoded() ? inferredCategoryCount(column.codes)
                            : inferredCategoryCount(column.values));
      if (inferred == invalidCategoryCount) return false;
      std::uint32_t declared = train.sources[j].declaredCategoryCount;
      categoryCounts[j] = declared > inferred ? declared : inferred;
      // the count itself must be representable, not merely each code: a
      // declared count reaches the store without passing the sweep, and the
      // midpoint grid is sized from it
      if (categoryCounts[j] > maxLevelsForKind(types[j])) return false;
    }
    if (splitsBySubset(j)) {
      numCuts[j] = 0;
      cutPoints[j].clear();
    } else if (types[j] == ColumnKind::orderedFactor) {
      fillCutsAtLevelMidpoints(j);
    } else {
      // a numeric column's grid is over its real values, which build widens a
      // coded column back to before it gets here
      deriveNumericCuts(j, columnIsCscBacked(j) ? nullptr : column.values);
    }
    return true;
  }

  /// A numeric column's grid from its values: \p values dense, or null to
  /// read CSC-backed column j's retained slice. The one derivation creation,
  /// a whole-data replacement and a refresh share, so the three give one grid
  /// for one column of values. It counts from requestedNumCuts[j] and not
  /// from the count the column holds, and holds each point once, so the grid
  /// has as many points as the values supply up to that count: fewer over a
  /// range narrower than the uniform rule's points resolve or with few
  /// distinct values under the quantile rule, and one over a single value or
  /// none.
  ///
  /// The uniform rule, on a column with at least two and fewer than
  /// requestedNumCuts[j] distinct finite values, places one cut in each gap
  /// between neighboring values, the quantile rule's grid for the same
  /// values, each weighted by the gap's width (weighGapsByWidth); otherwise
  /// it places its evenly spaced points, equally likely.
  ///
  /// A throw leaves the column's count, points and weights as they were.
  void deriveNumericCuts(size_t j, const double* values) {
    std::vector<double> heldPoints(cutPoints[j]), heldMass(cutMass[j]);
    std::uint32_t heldCount = numCuts[j];
    try {
      deriveNumericCutsInPlace(j, values);
    } catch (...) {
      cutPoints[j].swap(heldPoints);
      cutMass[j].swap(heldMass);
      numCuts[j] = heldCount;
      throw;
    }
  }

  /// deriveNumericCuts' body, writing the column's grid as it goes.
  void deriveNumericCutsInPlace(size_t j, const double* values) {
    cutMass[j].clear();
    if (useQuantiles) {
      QuantileGrid grid = values == nullptr
        ? quantileGridForCscColumn(j, requestedNumCuts[j])
        : quantileGridForColumn(values, requestedNumCuts[j]);
      numCuts[j] = grid.inducedNumCuts;
      fillCutsFromQuantileGrid(j, grid);
      return;
    }
    QuantileGrid grid;
    bool fewValues = values == nullptr
      ? collectFewDistinctCsc(j, requestedNumCuts[j], grid.sortedUnique)
      : collectFewDistinct(values, numObservations, false, requestedNumCuts[j],
                           grid.sortedUnique);
    if (fewValues && grid.sortedUnique.size() >= 2) {
      grid.inducedNumCuts =
        static_cast<std::uint32_t>(grid.sortedUnique.size() - 1);
      numCuts[j] = grid.inducedNumCuts;
      fillCutsFromQuantileGrid(j, grid);
      weighGapsByWidth(j, grid.sortedUnique);
    } else if (values == nullptr) {
      fillCutsUniformlyCsc(j);
    } else {
      fillCutsUniformly(j, values);
    }
  }

  /// The sorted distinct finite values among \p numValues \p values, with one
  /// zero more when \p implicitZero, into \p sorted when there are fewer than
  /// \p limit of them; false, \p sorted unspecified, once the limit is
  /// reached, which ends the scan. Values count as the quantile collectors
  /// count them (value + 0.0, so -0 and 0 are one). The scratch is a table
  /// sized to the limit and never to the rows, so the scan is linear in the
  /// rows it reads.
  static bool collectFewDistinct(const double* values, size_t numValues,
                                 bool implicitZero, std::uint32_t limit,
                                 std::vector<double>& sorted) {
    sorted.clear();
    if (limit == 0) return false;
    // open addressing over the values' bits at load at most a half; an empty
    // slot holds a NaN's bits, which no finite value has
    constexpr std::uint64_t emptySlot = ~std::uint64_t{0};
    size_t capacity = 4;
    while (capacity < 2 * static_cast<size_t>(limit)) capacity *= 2;
    std::vector<std::uint64_t> table(capacity, emptySlot);
    const size_t mask = capacity - 1;
    std::uint64_t last = emptySlot;
    auto insert = [&](double value) {
      std::uint64_t bits;
      std::memcpy(&bits, &value, sizeof bits);
      if (bits == last) return true;
      last = bits;
      size_t slot = static_cast<size_t>(
        (bits * 0x9e3779b97f4a7c15ULL) >> 32) & mask;
      while (table[slot] != emptySlot) {
        if (table[slot] == bits) return true;
        slot = (slot + 1) & mask;
      }
      if (sorted.size() + 1 >= limit) return false;
      table[slot] = bits;
      sorted.push_back(value);
      return true;
    };
    if (implicitZero && !insert(0.0)) return false;
    for (size_t i = 0; i < numValues; ++i)
      if (std::isfinite(values[i]) && !insert(values[i] + 0.0)) return false;
    std::sort(sorted.begin(), sorted.end());
    return true;
  }

  /// collectFewDistinct over CSC-backed column j's logical values: its
  /// retained entries, and a zero when a row is implicit.
  bool collectFewDistinctCsc(size_t j, std::uint32_t limit,
                             std::vector<double>& sorted) const {
    const CscColumnSlice& slice = train.sources[j].slice;
    return collectFewDistinct(slice.values, slice.numNonzero,
                              slice.numNonzero < numObservations, limit,
                              sorted);
  }

  /// Weights column j's one cut per gap by the gap's width, over the
  /// \p sorted distinct values the cuts separate: cutMass[j] holds the values
  /// themselves, or their halves where the range overflows, raised where a
  /// half rounds onto its neighbor so every weight stays positive. Equal
  /// widths - a 0/1 column, equally spaced integers, or equally spaced values
  /// whose widths differ only by the rounding of the values themselves, a few
  /// ulps of the largest - leave the cuts equally likely and the column
  /// unweighted. The tolerance is absolute, so gaps only a few ulps of the
  /// largest value wide count as equal even where their exact widths differ.
  void weighGapsByWidth(size_t j, const std::vector<double>& sorted) {
    size_t numValues = sorted.size();
    std::vector<double>& mass = cutMass[j];
    mass.assign(sorted.begin(), sorted.end());
    if (!std::isfinite(sorted[numValues - 1] - sorted[0])) {
      for (size_t k = 0; k < numValues; ++k) mass[k] = 0.5 * sorted[k];
      for (size_t k = 1; k < numValues; ++k)
        if (!(mass[k] > mass[k - 1]))
          mass[k] = std::nextafter(mass[k - 1], HUGE_VAL);
    }
    double width = mass[1] - mass[0];
    double tolerance = 4.0 * std::numeric_limits<double>::epsilon() *
      std::max(std::fabs(mass[0]), std::fabs(mass[numValues - 1]));
    bool equal = true;
    for (size_t k = 2; k < numValues && equal; ++k)
      equal = std::fabs((mass[k] - mass[k - 1]) - width) <= tolerance;
    if (equal) mass.clear();
  }

  /// Re-derive a column's grid for its current values, as creation would
  /// (deriveNumericCuts): the count the column held does not enter, and the
  /// new grid may be shorter or longer, so the caller moves the trees' splits
  /// onto it. A factor column of either kind has nothing to refresh: its grid
  /// follows its level table rather than its values, so re-deriving one from
  /// a replacement column would make the grid depend on call history - and
  /// for an ordered factor would replace the level midpoints with a uniform
  /// or quantile grid over the replacement's observed range, merging every
  /// level that range does not separate. The caller pre-checked the values
  /// against the table.
  void refreshCutsForColumn(size_t j, const double* column) {
    if (!isFactor(j)) deriveNumericCuts(j, column);
  }

  /// refreshCutsForColumn over CSC-backed column j's retained slice; the
  /// creation builders read the slice, so the grid is the one the dense
  /// refresh cuts over the materialized column.
  void refreshCutsForCscColumn(size_t j) {
    if (!isFactor(j)) deriveNumericCuts(j, nullptr);
  }

  /// cutsWouldRemainValid over one CSC source column not yet installed: its
  /// \p numNonzero stored \p values, the absent rows reading
  /// \p sourceImplicit. The answer is the dense check's on the materialized
  /// column.
  bool cutsWouldRemainValidCsc(size_t j, const double* values,
                               size_t numNonzero,
                               double sourceImplicit) const {
    bool implicitPresent = numNonzero < numObservations;
    if (isFactor(j)) {
      if (implicitPresent && !categoricalValueIsValid(j, sourceImplicit))
        return false;
      for (size_t k = 0; k < numNonzero; ++k)
        if (!categoricalValueIsValid(j, values[k])) return false;
    }
    return true;
  }

  /// Non-mutating feasibility check for values not yet installed: level-code
  /// validity for a factor column of either kind, whose grid is fixed by the
  /// level table. A numeric column always passes: its grid is derived from
  /// whatever values it is given.
  bool cutsWouldRemainValid(size_t j, const double* values) const {
    if (isFactor(j))
      for (size_t i = 0; i < numObservations; ++i)
        if (!categoricalValueIsValid(j, values[i])) return false;
    return true;
  }

  /// Install externally chosen cut points (strictly increasing) for a column and
  /// re-quantize its codes against them; x is the call-time predictor matrix
  /// the raw is read from (ignored for CSC-backed columns, which use their
  /// retained slice). The cut count may shrink or grow; the splits already on
  /// the column are the caller's to move onto the new grid (the sampler does,
  /// by position or by value, and merges what cannot stand). \p mass, when
  /// not null, is the grid's numCutPoints + 1 cutMass values; null leaves the
  /// cut points equally likely.
  void setCutPointsForColumn(size_t j, const double* cuts,
                             std::uint32_t numCutPoints, const double* x,
                             const double* mass = nullptr) {
    // a factor column's grid is the level table's, fixed at build: an
    // externally chosen one would strand its codes off their own levels, and
    // it retains no raw to re-quantize against one. A caller choosing a grid
    // refuses one first; an install that adopts a state's grid hands in
    // every column that splits by threshold and relies on this return to
    // leave an ordered factor's as it is
    if (isFactor(j)) return;
    // the grid is built aside and swapped in, so a throw leaves the column's
    // count, points and weights together
    std::vector<double> points(cuts, cuts + numCutPoints);
    std::vector<double> weights;
    if (mass != nullptr) weights.assign(mass, mass + numCutPoints + 1);
    cutPoints[j].swap(points);
    cutMass[j].swap(weights);
    numCuts[j] = numCutPoints;
    quantizeColumn(j, rawColumnForRequantize(j, x));
    if (numTestObservations > 0) quantizeTestColumn(j);
  }

  /// Quantize column j's dense raw values into block against the current cuts,
  /// raising hasMissingOut[j], when non-null, on a missing value; a flag
  /// already up stays up. observe
  /// is invoked as observe(i, column, code) for each cell just before column[i]
  /// is overwritten, giving a caller the old code without a second pass; it is a
  /// compile-time functor, inlined away for the no-op case.
  template <typename Observer>
  void quantizeDenseObserved(CodeBlock& block, size_t numRows, size_t j,
                             const double* raw, std::uint8_t* hasMissingOut,
                             Observer observe) {
    xint_t* column = block.codes.data() + block.codeOffsets[j];
    std::uint8_t anyMissing = 0;
    for (size_t i = 0; i < numRows; ++i) {
      xint_t code = codeFor(j, raw[i]);
      if (isNA(raw[i])) anyMissing = 1;
      observe(i, column, code);
      column[i] = code;
    }
    if (hasMissingOut != nullptr) hasMissingOut[j] |= anyMissing;
  }

  /// train tracks missingness; test tracks none and passes null.
  void quantizeDenseInto(CodeBlock& block, size_t numRows, size_t j,
                         const double* raw, std::uint8_t* hasMissingOut) {
    quantizeDenseObserved(block, numRows, j, raw, hasMissingOut,
                          [](size_t, const xint_t*, xint_t) {});
  }

  /// The code channel's sibling: the same codes the double arm would write,
  /// reached without the widen. Two things must match it cell for cell. The
  /// missing marker is naDenseCode rather than a NaN, and it takes the SAME
  /// reserved code a NaN takes - narrowing it as though it were a level would
  /// make it a legal-looking category. And it must raise hasMissingOut as the
  /// double arm does, since an unflagged column consumes no missing-direction
  /// draw and every draw after it would shift.
  void quantizeDenseCodesInto(CodeBlock& block, size_t numRows, size_t j,
                              const std::int32_t* raw,
                              std::uint8_t* hasMissingOut) {
    xint_t* column = block.codes.data() + block.codeOffsets[j];
    xint_t missingCode = splitsBySubset(j)
      ? missingCategoryCode(categoryCounts[j]) : naCode;
    std::uint8_t anyMissing = 0;
    for (size_t i = 0; i < numRows; ++i) {
      if (raw[i] == naDenseCode) {
        column[i] = missingCode;
        anyMissing = 1;
        continue;
      }
      column[i] = codeFor(j, static_cast<double>(raw[i]));
    }
    if (hasMissingOut != nullptr) hasMissingOut[j] |= anyMissing;
  }

  /// Quantize a CSC-backed column j into block against its current cuts: rank
  /// columns rewrite their packed codes and zero code in place (the pattern is
  /// fixed at build), densified ones fill with the zero code and scatter the
  /// stored entries. A categorical column's implicit rows carry the reference
  /// level's level-order code; an ordinal column's carry the quantized zero.
  /// Missing values are stored NaN entries and take the reserved code, raising
  /// hasMissingOut[j] when non-null.
  void quantizeCscColumnInto(CodeBlock& block, size_t numRows, size_t j,
                             std::uint8_t* hasMissingOut) {
    const CscColumnSlice& slice = block.sources[j].slice;
    xint_t zeroCode =
      splitsBySubset(j) ? block.sources[j].refCode : codeFor(j, 0.0);
    std::uint8_t anyMissing = 0;
    if (block.columnIsSparse(j)) {
      SparseColumnData& sparse =
        block.sparseColumns[static_cast<size_t>(block.sources[j].rankSlot)];
      sparse.zeroCode = zeroCode;
      for (size_t k = 0; k < slice.numNonzero; ++k) {
        size_t i = static_cast<size_t>(slice.rows[k]);
        std::uint64_t word = sparse.bits[i >> 6];
        size_t rank = sparse.wordRanks[i >> 6] +
          static_cast<size_t>(countBits(
            word & ((std::uint64_t{1} << (i & 63u)) - 1u)));
        sparse.nzCodes[rank] = codeFor(j, slice.values[k]);
        if (isNA(slice.values[k])) anyMissing = 1;
      }
    } else {
      xint_t* column = block.codes.data() + block.codeOffsets[j];
      for (size_t i = 0; i < numRows; ++i) column[i] = zeroCode;
      for (size_t k = 0; k < slice.numNonzero; ++k) {
        column[static_cast<size_t>(slice.rows[k])] =
          codeFor(j, slice.values[k]);
        if (isNA(slice.values[k])) anyMissing = 1;
      }
    }
    if (hasMissingOut != nullptr) hasMissingOut[j] |= anyMissing;
  }

  /// Build column j's rank-bitmap pattern in block from its retained CSC slice
  /// (rankStorage). A non-sparse column has none. Must precede the quantize
  /// that writes nzCodes by rank.
  void buildRankStorageInto(CodeBlock& block, size_t numRows, size_t j) {
    if (!block.columnIsSparse(j)) return;
    block.sparseColumns[static_cast<size_t>(block.sources[j].rankSlot)] =
      rankStorage(block.sources[j].slice, numRows);
  }

  /// The rank-bitmap pattern of \p slice's rows among \p numRows: the fixed
  /// bits and wordRanks, and one code to be written for each entry.
  static SparseColumnData rankStorage(const CscColumnSlice& slice,
                                      size_t numRows) {
    SparseColumnData sparse;
    size_t numWords = (numRows + 63) / 64;
    sparse.bits.assign(numWords, 0);
    sparse.wordRanks.assign(numWords, 0);
    sparse.nzCodes.assign(slice.numNonzero, 0);
    for (size_t k = 0; k < slice.numNonzero; ++k) {
      size_t i = static_cast<size_t>(slice.rows[k]);
      sparse.bits[i >> 6] |= std::uint64_t{1} << (i & 63u);
    }
    std::uint32_t runningRank = 0;
    for (size_t w = 0; w < numWords; ++w) {
      sparse.wordRanks[w] = runningRank;
      runningRank += static_cast<std::uint32_t>(countBits(sparse.bits[w]));
    }
    return sparse;
  }

  /// Re-quantize column j's codes from column (the dense raw, or null for a
  /// CSC-backed column, which reads its retained slice), refreshing the
  /// gathered raw copy of a leaf-covariate column in the same pass.
  void quantizeColumn(size_t j, DenseColumnValues column) {
    if (columnIsCscBacked(j)) {
      quantizeCscColumnInto(train, numObservations, j, hasMissing.data());
      noteCodes(j);
      return;
    }
    if (column.isCoded())
      quantizeDenseCodesInto(train, numObservations, j, column.codes,
                             hasMissing.data());
    else
      quantizeDenseInto(train, numObservations, j, column.values,
                        hasMissing.data());
    noteCodes(j);
    std::int32_t slot = gatheredSlotForColumn(j);
    if (slot < 0) return;
    // a leaf covariate reads raw doubles whatever channel the column arrived
    // in, so a coded one widens here rather than losing its gathered copy
    double* gathered =
      gatheredRawValues.data() + static_cast<size_t>(slot) * numObservations;
    if (!column.isCoded()) {
      // memcpy is undefined on a null source even for zero bytes, and a
      // rowless column carries no values pointer
      if (numObservations != 0)
        std::memcpy(gathered, column.values, numObservations * sizeof(double));
      return;
    }
    for (size_t i = 0; i < numObservations; ++i) gathered[i] = column.at(i);
  }

  /// Raises the \p flags that \p given, a byte per column, marks; null marks
  /// none.
  static void raiseFlags(std::vector<std::uint8_t>& flags,
                         const std::uint8_t* given) {
    if (given == nullptr) return;
    for (size_t j = 0; j < flags.size(); ++j) flags[j] |= given[j] != 0 ? 1 : 0;
  }

  /// Records in hasVaried and levelsSeen the codes just written to training
  /// column j. Reads none of them where neither has more to learn.
  void noteCodes(size_t j) {
    if (hasVaried[j] == 0 && train.columnVaries(j, numObservations))
      hasVaried[j] = 1;
    if (!isFactor(j)) return;
    std::vector<std::uint64_t>& seen(levelsSeen[j]);
    seen.resize(maskWordsForCount(categoryCounts[j]), 0);
    if (maskPopcount(seen.data(), seen.size()) < categoryCounts[j]) {
      train.markLevels(j, numObservations, categoryCounts[j], seen.data());
      markNeighborBesideMissing(j);
    }
  }

  /// Counts the level above the one held, or below it where that is the last,
  /// as seen once ordered factor \p j has held a missing value and one level
  /// alone: the cut between parts those two, as the one cut of a one-level
  /// factor does, and stays one a tree may hold whatever level is seen next.
  void markNeighborBesideMissing(size_t j) {
    std::vector<std::uint64_t>& seen(levelsSeen[j]);
    const std::uint32_t numLevels = categoryCounts[j];
    if (types[j] != ColumnKind::orderedFactor || numLevels < 2 ||
        hasVaried[j] == 0 || maskPopcount(seen.data(), seen.size()) != 1)
      return;
    std::uint32_t held = 0;
    while (!maskTestBit(seen.data(), held)) ++held;
    maskSetBit(seen.data(), held + 1 < numLevels ? held + 1 : held - 1);
  }

  /// Marks as seen the codes in each factor column's entry of \p given, one a
  /// predictor; null marks none.
  void raiseLevelsSeen(const std::vector<std::vector<std::uint32_t>>* given) {
    if (given == nullptr) return;
    for (size_t j = 0; j < numPredictors; ++j)
      for (std::uint32_t code : (*given)[j])
        maskSetBit(levelsSeen[j].data(), code);
  }

  /// Re-quantize test column j against the current cuts. A CSC-backed column
  /// (the CSC-backed columns of a mixed test build) reads its retained owned
  /// slice; a real-valued dense-backed one reads its slice of ownedTestValues.
  /// A FACTOR test column has nothing to re-quantize from and needs nothing:
  /// its grid follows the training level table, which is fixed at build, so
  /// the codes buildTest wrote against it stay current. The test side gates no
  /// draws, so it tracks no missingness.
  void quantizeTestColumn(size_t j) {
    if (test.columnIsCscBacked(j)) {
      quantizeCscColumnInto(test, numTestObservations, j, nullptr);
      return;
    }
    const double* raw = test.sources[j].residentRaw;
    if (raw == nullptr) return;
    quantizeDenseInto(test, numTestObservations, j, raw, nullptr);
  }

  /// Designate the columns ingest owns a raw copy of, so
  /// rawColumn serves them after the build borrow releases. gatherColumns are
  /// a sampler's leaf covariates, or a data handle's declared columns; the
  /// buffers fill as each column quantizes. Cleared when nothing is gathered.
  void setupGatheredColumns(const size_t* gatherColumns,
                            size_t numGatherColumns) {
    gatheredRawColumns.assign(gatherColumns, gatherColumns + numGatherColumns);
    gatheredRawValues.assign(numGatherColumns * numObservations, 0.0);
  }

  /// Reset the per-column source storage to the dense-empty baseline: every
  /// column denseCallSupplied, no CSC or rank backing, no gathered raw, no
  /// recorded missingness, variation or level. Every train builder resets
  /// through here, then overwrites the per-column source descriptors the view's
  /// storage kinds own (a mapped build the CSC slices, counts, and reference
  /// codes; an unmapped one the gathered raw via setupGatheredColumns).
  /// numPredictors must already hold the new column count; codes/codeOffsets
  /// and the cut grid are sized by each builder.
  void resetTrainStorage() {
    train.sources.assign(numPredictors, ColumnSource{});
    train.sparseColumns.clear();
    builtFromCsc = false;
    hasSparse = false;
    hasMissing.assign(numPredictors, 0);
    hasVaried.assign(numPredictors, 0);
    levelsSeen.assign(numPredictors, {});
    gatheredRawColumns.clear();
    gatheredRawValues.clear();
    gatheredRawTestValues.clear();
    // no CSC-backed columns until a CSC/mixed build re-sizes these; a dense
    // build leaves them empty and never reaches the mutation-owned path
    ownedCscRows.clear();
    ownedCscValues.clear();
    cscColumnOwned.clear();
    // likewise no owned dense block until a mapped build copies one
    ownedDenseValues.clear();
  }

  /// The one reading of a predictor view into the training side, a build's and
  /// a whole-data replacement's: lays the columns out by the storage the view
  /// gives them, keeps the raws the store must, makes each column's grid and
  /// quantizes the column onto it. The store's kinds, numPredictors and
  /// density cutoff are set already, and whatever training rows it held are
  /// replaced, its missing-value flags among them. Any test rows are dropped,
  /// their codes being over the grids that were.
  ///
  /// An UNMAPPED view is dense: column j quantizes from dense column
  /// j of source.denseValues, read for the call only, and the store retains no
  /// raw - a later re-quantize reads whatever matrix its caller hands over.
  /// gatherColumns then names the columns whose raw values a leaf model (or a
  /// data handle's declared designation) must still see after the borrow
  /// releases, and the store owns a copy of each.
  ///
  /// A MAPPED view mixes storage. A nonnegative source names a dense column of
  /// the view, read through whichever value channel holds it and quantized
  /// with the same dense arithmetic, categorical allowed; a negative one names
  /// CSC column ~sourceOf(j) of the triple, which takes rank-bitmap storage at
  /// or below the store's sparseDensityCutoff nonzero fraction and densified
  /// codes above, its borrowed slice serving re-quantization either way. The CSC
  /// triple stays borrowed until a column's first mutation repoints it at owned
  /// nonzeros, or until the next ingest.
  ///
  /// Of the dense-backed columns, the REAL-VALUED ones are COPIED into
  /// ownedDenseValues, so the host's block need not outlive the call and a
  /// mutation writes the new values through the store's own copy. A FACTOR
  /// column is copied nowhere - its cells are level codes the codes already
  /// carry, and its grid follows the level table, so it never re-quantizes.
  /// gatherColumns does not apply to a mapped view: the store keeps what
  /// rawColumn reads of each of its columns, the copy, the codes or the slice.
  ///
  /// \p makeGrid is called as makeGrid(j, column) once column j can be read,
  /// through \p column where it is dense-backed and through its retained slice
  /// where it is not, and leaves its grid in place. False from it stops the
  /// ingest and is returned, the store left partly filled for the caller to
  /// discard.
  template <typename MakeGrid>
  [[nodiscard]] bool ingest(const PredictorSource& source,
                            const size_t* gatherColumns,
                            size_t numGatherColumns, MakeGrid&& makeGrid) {
    const size_t n = source.numRows, p = numPredictors;
    const bool mapped = source.isMapped();
    numObservations = n;
    train.codeOffsets.assign(p, 0);
    resetTrainStorage();
    if (mapped) {
      // this branch owns the per-column CSC sources: borrowed slices,
      // densified/rank backing, and the reference codes of CSC-backed
      // categoricals (declared level counts ride both storage kinds, below)
      builtFromCsc = true;
      // per-column owned-mutation storage, empty until a column is first
      // mutated
      ownedCscRows.assign(p, {});
      ownedCscValues.assign(p, {});
      cscColumnOwned.assign(p, 0);
    }
    // the mapped arm's own dense block: one slice per predictor whose values
    // are real numbers, so a factor column costs it nothing. Creation peaks at
    // the host's transient assembly beside this copy of the columns it keeps
    std::vector<size_t> residentSlot(p, 0);
    size_t numResidentColumns = 0;
    if (mapped)
      for (size_t j = 0; j < p; ++j) {
        if (source.sourceOf(j) < 0 || isFactor(j)) continue;
        residentSlot[j] = numResidentColumns++;
      }
    ownedDenseValues.assign(numResidentColumns * n, 0.0);

    size_t numDenseCodes = 0;
    for (size_t j = 0; j < p; ++j) {
      ColumnSource& desc = train.sources[j];
      // the declared level table rides every storage kind: a dense-backed
      // factor inside a container declares one exactly as a CSC-backed one
      desc.declaredCategoryCount = source.categoryCountOf(j);
      std::int32_t columnSource = source.sourceOf(j);
      if (!mapped) {
        // dense build: codes packed column for column, re-quantized from
        // whatever matrix a later caller supplies
        train.codeOffsets[j] = numDenseCodes;
        numDenseCodes += n;
        continue;
      }
      if (columnSource >= 0) {
        if (isFactor(j)) {
          desc.kind = ColumnSourceKind::denseCodesOnly;
        } else {
          desc.kind = ColumnSourceKind::denseResident;
          // the block is sized above, so no later assign moves these
          desc.residentRaw = ownedDenseValues.data() + residentSlot[j] * n;
          // the copy widens a coded real-valued column exactly as a per-cell
          // read of it would, so the grid below is over real values whichever
          // channel the host held them in
          DenseColumnValues column = source.denseColumn(j);
          if (column.isCoded()) {
            for (size_t i = 0; i < n; ++i) desc.residentRaw[i] = column.at(i);
          } else if (n != 0) {
            // memcpy is undefined on a null source even for zero bytes, and a
            // rowless view carries no values pointer
            std::memcpy(desc.residentRaw, column.values, n * sizeof(double));
          }
        }
        train.codeOffsets[j] = numDenseCodes;
        numDenseCodes += n;
        continue;
      }
      size_t cscColumn = static_cast<size_t>(~columnSource);
      size_t begin = static_cast<size_t>(source.cscColumnPointers[cscColumn]);
      size_t end = static_cast<size_t>(source.cscColumnPointers[cscColumn + 1]);
      desc.slice = { source.cscValues + begin, source.cscRowIndices + begin,
                     end - begin };
      desc.refCode = source.referenceCodeOf(j);
      bool sparse = static_cast<double>(end - begin) <=
        sparseDensityCutoff * static_cast<double>(n);
      if (sparse) {
        desc.kind = ColumnSourceKind::cscRank;
        desc.rankSlot = static_cast<std::int32_t>(train.sparseColumns.size());
        train.sparseColumns.emplace_back();
      } else {
        desc.kind = ColumnSourceKind::cscDensified;
        train.codeOffsets[j] = numDenseCodes;
        numDenseCodes += n;
      }
    }
    train.codes.resize(numDenseCodes);
    hasSparse = !train.sparseColumns.empty();

    // a dense build retains no raw, so it copies the designated columns; a
    // mapped one keeps what rawColumn reads of every column
    if (!mapped) setupGatheredColumns(gatherColumns, numGatherColumns);

    // scratch for a coded column of NUMERIC kind, whose grid is over real
    // values: one column at a time, and only for a host that codes a column
    // the store does not read as a factor
    std::vector<double> widened;
    for (size_t j = 0; j < p; ++j) {
      buildRankStorageInto(train, n, j);
      // the raw a column quantizes from: the store's own dense slice where it
      // keeps one, the call's own channel otherwise - an unmapped column, and
      // a mapped FACTOR column, whose codes are its values - and neither for a
      // CSC-backed column (which reads its retained slice)
      DenseColumnValues column =
        train.sources[j].kind == ColumnSourceKind::denseResident
          ? DenseColumnValues(train.sources[j].residentRaw)
          : source.denseColumn(j);
      if (column.isCoded() && !isFactor(j)) {
        widened.resize(n);
        for (size_t i = 0; i < n; ++i) widened[i] = column.at(i);
        column = DenseColumnValues(widened.data());
      }
      if (!makeGrid(j, column)) return false;
      quantizeColumn(j, column);
    }
    refreshCategoricalTiers();
    resetTestStorage();
    return true;
  }

  /// Build the training store from a borrowed predictor view (PredictorSource)
  /// against a fresh cut grid, reading it as ingest does. maxNumCutsPerColumn,
  /// when non-null, overrides maxNumCutsScalar per column. The host validates
  /// STRUCTURE - CSC row indices unique and in range per column - since the
  /// quantize trusts it; factor level codes the build checks itself, below.
  ///
  /// False REFUSES the build: some cell of a factor column is not a level code
  /// the store can represent, or some column asks for no cuts or for more than
  /// maxNumCutsRepresentable. The store is left partly built and the caller
  /// discards it - a creation build has nothing to preserve - and the refusal
  /// travels out as a status rather than an exception, since the hosts that
  /// raise on it cross a C boundary.
  ///
  /// supplied names the numeric columns whose grids and weights the host
  /// gives (SuppliedCutGrid): each is installed in place of its derivation,
  /// before the column is quantized, whatever requestedNumCuts says.
  [[nodiscard]] bool build(const PredictorSource& source,
                           const std::uint32_t* maxNumCutsPerColumn,
                           std::uint32_t maxNumCutsScalar, bool useQuantiles_,
                           const size_t* gatherColumns = nullptr,
                           size_t numGatherColumns = 0,
                           const SuppliedCutGrid& supplied = {}) {
    const size_t p = source.numColumns;
    isView = false;
    numPredictors = p;
    useQuantiles = useQuantiles_;
    if (source.columnTypes != nullptr) {
      types.assign(source.columnTypes, source.columnTypes + p);
    } else {
      types.assign(p, ColumnKind::numeric);
    }
    cutPoints.resize(p);
    numCuts.resize(p);
    cutMass.assign(p, std::vector<double>());
    categoryCounts.assign(p, 0);
    if (maxNumCutsPerColumn != nullptr) {
      requestedNumCuts.assign(maxNumCutsPerColumn, maxNumCutsPerColumn + p);
    } else {
      requestedNumCuts.assign(p, maxNumCutsScalar);
    }
    // keep the reserved missing code out of the real code range. A request
    // past the ceiling is REFUSED rather than quantized onto a grid the
    // caller did not ask for: silently returning 65533 cuts for 100000 is a
    // different model with no notice, and the level counts a few lines below
    // have always refused by name. Zero is refused too: the quantile grid
    // divides by it and the uniform one leaves a column no state can hold.
    for (size_t j = 0; j < p; ++j)
      if (requestedNumCuts[j] < 1 ||
          requestedNumCuts[j] > maxNumCutsRepresentable)
        return false;
    return ingest(source, gatherColumns, numGatherColumns,
                  [&](size_t j, DenseColumnValues column) {
                    if (types[j] != ColumnKind::numeric ||
                        !supplied.suppliesColumn(j))
                      return buildCutsForColumn(j, column);
                    installSuppliedGrid(j, supplied);
                    return true;
                  });
  }

  /// Dense convenience spelling: a plain column-major matrix, no map.
  /// columnTypes may be null for all-ordinal; categoryCounts_, when supplied,
  /// is the host's declared level count per column (0 = infer from the codes).
  [[nodiscard]] bool build(const double* x_, size_t n, size_t p,
                           const std::uint32_t* maxNumCuts_, bool useQuantiles_,
                           const ColumnKind* columnTypes = nullptr,
                           const size_t* gatherColumns = nullptr,
                           size_t numGatherColumns = 0,
                           const std::uint32_t* categoryCounts_ = nullptr) {
    return build(densePredictorSource(x_, n, p, columnTypes, categoryCounts_),
                 maxNumCuts_, 0, useQuantiles_, gatherColumns,
                 numGatherColumns);
  }

  [[nodiscard]] bool build(const double* x_, size_t n, size_t p,
                           std::uint32_t maxNumCuts_,
                           bool useQuantiles_ = false,
                           const ColumnKind* columnTypes = nullptr,
                           const size_t* gatherColumns = nullptr,
                           size_t numGatherColumns = 0,
                           const std::uint32_t* categoryCounts_ = nullptr) {
    return build(densePredictorSource(x_, n, p, columnTypes, categoryCounts_),
                 nullptr, maxNumCuts_, useQuantiles_, gatherColumns,
                 numGatherColumns);
  }

  /// Clear the owned-CSC test payload (the packed nonzeros); the per-column CSC
  /// state now lives in test.sources, which callers reset directly.
  void clearTestCscSources() {
    ownedTestCscValues.clear();
    ownedTestCscRows.clear();
  }

  /// Reset the whole test store to empty: no test rows or codes, no CSC or rank
  /// test backing, no test offset or bases. The reset-to-empty test sites route
  /// through here; active test builders size the fields they populate and keep
  /// any caller-owned test offset and bases.
  void resetTestStorage() {
    numTestObservations = 0;
    ownedTestValues.clear();
    gatheredRawTestValues.clear();
    test.codes.clear();
    test.codeOffsets.clear();
    test.sources.clear();
    test.sparseColumns.clear();
    clearTestCscSources();
    testOffset = nullptr;
    testOffsetFollows = false;
    testBases.clear();
  }

  /// Whether the test rows have an offset, their own or their training rows'.
  bool hasTestOffset() const {
    return testOffset != nullptr || testOffsetFollows;
  }

  /// Adds to \p out, one value per test row, the offset of test rows that
  /// follow the training rows' (testOffsetFollows), whose offset is
  /// \p trainingOffset, null for none.
  void addFollowedTestOffset(const double* trainingOffset, double* out) const {
    if (trainingOffset == nullptr) {
      if (testOffset != nullptr)
        misc_addVectorsInPlace(testOffset, numTestObservations, out);
      return;
    }
    for (size_t first = 0; first < numTestObservations;
         first += numObservations) {
      double* rows = out + first;
      if (testOffset == nullptr) {
        misc_addVectorsInPlace(trainingOffset, numObservations, rows);
      } else {
        // summed first, as a test offset of the two would be
        const double* change = testOffset + first;
        for (size_t i = 0; i < numObservations; ++i)
          rows[i] += trainingOffset[i] + change[i];
      }
    }
  }

  /// Whether every factor cell of a view of new rows, training or test, is a
  /// level code of its column's table: each dense-backed column's slice, each
  /// CSC-backed column's stored nonzeros, and - for a subset-splitting column,
  /// whose implicit rows read it rather than a quantized zero - its reference
  /// code. The table is the one fixed at build, never re-derived from the new
  /// rows, so the question is membership in it rather than the
  /// representability the build's count sweep asks. A column the host declared
  /// a factor is a factor in every view, so a value between two levels is
  /// refused rather than quantized onto the nearest boundary.
  bool levelCodesAreValid(const PredictorSource& source) const {
    for (size_t j = 0; j < numPredictors; ++j) {
      if (!isFactor(j)) continue;
      std::int32_t columnSource = source.sourceOf(j);
      if (columnSource >= 0) {
        DenseColumnValues column = source.denseColumn(j);
        // the ingest would read through the same absence; a view of no rows
        // has nothing to read and carries no values
        if (!column.isPresent() && source.numRows != 0) return false;
        for (size_t i = 0; i < source.numRows; ++i)
          if (!categoricalValueIsValid(j, column.at(i))) return false;
        continue;
      }
      size_t cscColumn = static_cast<size_t>(~columnSource);
      size_t end = static_cast<size_t>(source.cscColumnPointers[cscColumn + 1]);
      for (size_t k = static_cast<size_t>(source.cscColumnPointers[cscColumn]);
           k < end; ++k)
        if (!categoricalValueIsValid(j, source.cscValues[k])) return false;
      if (splitsBySubset(j) &&
          !categoricalValueIsValid(
            j, static_cast<double>(source.referenceCodeOf(j))))
        return false;
    }
    return true;
  }

  /// Build the test store from a borrowed predictor view against the training
  /// cut grid (already built, shared by identity; numCuts and cutPoints are not
  /// rebuilt). Column j reads dense column sourceOf(j) of the view - in
  /// whichever value channel holds it, so a host whose factor columns are
  /// int32 level codes hands them over as integers - or CSC column ~sourceOf(j)
  /// of the triple otherwise, which takes rank-bitmap storage at or below the
  /// store's sparseDensityCutoff nonzero fraction and densified codes above,
  /// the training tier rule per column. An unmapped view is the plain test matrix,
  /// dense column for dense column. source.referenceCodes gives each
  /// CSC-backed categorical test column its reference level code (the code the
  /// implicit rows take).
  ///
  /// The test store owns every raw it KEEPS, whatever the view's shape, so no
  /// borrowed pointer survives the call: the real-valued dense columns are
  /// copied into ownedTestValues (packed per predictor over the columns it
  /// serves) and the CSC nonzero values+rows into their own buffers, and a
  /// later cut change re-quantizes from those copies. A FACTOR test column
  /// keeps only its codes: it never re-quantizes.
  ///
  /// False REFUSES the view, leaving the test store untouched: some factor
  /// cell it would ingest is not a level code of that column's table. The
  /// table is the training one, fixed at build, so the check runs before
  /// anything is written rather than riding the quantize as the training
  /// side's does.
  [[nodiscard]] bool buildTest(const PredictorSource& source) {
    TestStoreHooks& hooks = testStoreHooks();
    if (hooks.failNextBuild.load(std::memory_order_relaxed) &&
        hooks.failNextBuild.exchange(false))
      throw std::bad_alloc();
    if (!levelCodesAreValid(source)) return false;
    size_t p = numPredictors, numTest = source.numRows;
    numTestObservations = numTest;

    gatheredRawTestValues.clear();
    test.sources.assign(p, ColumnSource{});
    test.sparseColumns.clear();
    test.codeOffsets.assign(p, 0);

    // the dense block holds the real-valued columns only, one slice per
    // predictor that takes one; a factor column's slot stays absent
    std::vector<size_t> residentSlot(p, 0);
    size_t numResidentColumns = 0;
    for (size_t j = 0; j < p; ++j) {
      if (source.sourceOf(j) < 0 || isFactor(j)) continue;
      residentSlot[j] = numResidentColumns++;
    }
    ownedTestValues.assign(numResidentColumns * numTest, 0.0);

    // own the CSC nonzeros: pack them so each column's slice points into
    // storage that never reallocates for the store's lifetime
    size_t totalNonzero = 0;
    for (size_t j = 0; j < p; ++j)
      if (source.sourceOf(j) < 0) {
        size_t cscColumn = static_cast<size_t>(~source.sourceOf(j));
        totalNonzero +=
          static_cast<size_t>(source.cscColumnPointers[cscColumn + 1] -
                              source.cscColumnPointers[cscColumn]);
      }
    ownedTestCscValues.resize(totalNonzero);
    ownedTestCscRows.resize(totalNonzero);

    size_t numDenseCodes = 0, cursor = 0;
    for (size_t j = 0; j < p; ++j) {
      ColumnSource& desc = test.sources[j];
      std::int32_t columnSource = source.sourceOf(j);
      if (columnSource >= 0) {
        if (isFactor(j)) {
          desc.kind = ColumnSourceKind::denseCodesOnly;
        } else {
          desc.kind = ColumnSourceKind::denseResident;
          // the block is sized above, so no later assign moves these
          desc.residentRaw =
            ownedTestValues.data() + residentSlot[j] * numTest;
          // the copy widens a coded real-valued column exactly as a per-cell
          // read of it would
          DenseColumnValues column = source.denseColumn(j);
          if (column.isCoded()) {
            for (size_t i = 0; i < numTest; ++i)
              desc.residentRaw[i] = column.at(i);
          } else if (numTest != 0) {
            // dropping the test data is a rowless view with no values
            // pointer, and memcpy is undefined on a null source even for
            // zero bytes
            std::memcpy(desc.residentRaw, column.values,
                        numTest * sizeof(double));
          }
        }
        test.codeOffsets[j] = numDenseCodes;
        numDenseCodes += numTest;
        continue;
      }
      size_t cscColumn = static_cast<size_t>(~columnSource);
      size_t begin = static_cast<size_t>(source.cscColumnPointers[cscColumn]);
      size_t end = static_cast<size_t>(source.cscColumnPointers[cscColumn + 1]);
      size_t numNonzero = end - begin;
      // an all-implicit column stores nothing, and neither the source nor
      // the owned buffer need hold a pointer then; memcpy is undefined on a
      // null argument even for zero bytes
      if (numNonzero != 0) {
        std::memcpy(ownedTestCscValues.data() + cursor,
                    source.cscValues + begin, numNonzero * sizeof(double));
        std::memcpy(ownedTestCscRows.data() + cursor,
                    source.cscRowIndices + begin, numNonzero * sizeof(int));
      }
      desc.slice = { ownedTestCscValues.data() + cursor,
                     ownedTestCscRows.data() + cursor, numNonzero };
      desc.refCode = source.referenceCodeOf(j);
      cursor += numNonzero;
      bool sparse = static_cast<double>(numNonzero) <=
        sparseDensityCutoff * static_cast<double>(numTest);
      if (sparse) {
        desc.kind = ColumnSourceKind::cscRank;
        desc.rankSlot = static_cast<std::int32_t>(test.sparseColumns.size());
        test.sparseColumns.emplace_back();
      } else {
        desc.kind = ColumnSourceKind::cscDensified;
        test.codeOffsets[j] = numDenseCodes;
        numDenseCodes += numTest;
      }
    }
    test.codes.resize(numDenseCodes);

    for (size_t j = 0; j < p; ++j) {
      buildRankStorageInto(test, numTest, j);
      if (test.columnIsCscBacked(j) ||
          test.sources[j].kind == ColumnSourceKind::denseResident) {
        quantizeTestColumn(j);
        continue;
      }
      // a factor test column retains no raw, so it quantizes here from the
      // borrowed channel that holds it - the one pass its codes ever need
      DenseColumnValues column = source.denseColumn(j);
      if (column.isCoded())
        quantizeDenseCodesInto(test, numTest, j, column.codes, nullptr);
      else
        quantizeDenseInto(test, numTest, j, column.values, nullptr);
    }
    return true;
  }

  /// Dense convenience spelling: own a copy of a plain column-major test
  /// matrix and quantize it against the current cuts.
  [[nodiscard]] bool buildTest(const double* x_test_, size_t numTest) {
    return buildTest(densePredictorSource(x_test_, numTest, numPredictors));
  }

  /// A row- and column-subset view of a built parent store: copies the
  /// parent's cut structure and gathers the subset's codes, so the view bins
  /// identically to the parent by construction; testRows also index the
  /// parent's observations. columns, when given, selects the parent columns
  /// the view spans (view-local column j reads parent column columns[j]); null
  /// spans every parent column, the full-span view unchanged. Views hold no
  /// re-quantizable raw (hasRequantizeSource is false), which rules out every
  /// mutation and re-quantize path here; callers enforce that; isView records
  /// the provenance. rawColumnsToGather names the view's own columns whose raw
  /// values a leaf model reads (linear leaves): their subset values are copied
  /// so rawColumn serves them, and a leaf over the view derives its
  /// standardization from them, its own rows. The view is self-contained:
  /// nothing references the parent after this returns.
  void buildFromParent(const ColumnStore& parent, const size_t* rows,
                       size_t numRows, const size_t* testRows,
                       size_t numTestRows,
                       const size_t* rawColumnsToGather = nullptr,
                       size_t numRawColumnsToGather = 0,
                       const size_t* columns = nullptr, size_t numColumns = 0) {
    isView = true;
    numObservations = numRows;
    numPredictors = columns != nullptr ? numColumns : parent.numPredictors;
    useQuantiles = parent.useQuantiles;
    // the gathered columns densify regardless, but a test store built on this
    // view later still lays out by the parent's choice
    sparseDensityCutoff = parent.sparseDensityCutoff;
    // view-local column j reads parent column parentColumns[j]; the absent
    // list is the identity, so the full-span view stays byte-for-byte
    std::vector<size_t> parentColumns(numPredictors);
    for (size_t j = 0; j < numPredictors; ++j)
      parentColumns[j] = columns != nullptr ? columns[j] : j;
    if (columns != nullptr) {
      types.resize(numPredictors);
      cutPoints.resize(numPredictors);
      numCuts.resize(numPredictors);
      cutMass.resize(numPredictors);
      categoryCounts.resize(numPredictors);
      requestedNumCuts.resize(numPredictors);
      for (size_t j = 0; j < numPredictors; ++j) {
        types[j] = parent.types[parentColumns[j]];
        cutPoints[j] = parent.cutPoints[parentColumns[j]];
        cutMass[j] = parent.cutMass[parentColumns[j]];
        numCuts[j] = parent.numCuts[parentColumns[j]];
        categoryCounts[j] = parent.categoryCounts[parentColumns[j]];
        requestedNumCuts[j] = parent.requestedNumCuts[parentColumns[j]];
      }
    } else {
      types = parent.types;
      cutPoints = parent.cutPoints;
      cutMass = parent.cutMass;
      numCuts = parent.numCuts;
      categoryCounts = parent.categoryCounts;
      requestedNumCuts = parent.requestedNumCuts;
    }
    // views densify: gathered codes are fully dense whatever the parent's
    // per-column storage
    train.codes.resize(numRows * numPredictors);
    train.codeOffsets.resize(numPredictors);
    for (size_t j = 0; j < numPredictors; ++j) train.codeOffsets[j] = j * numRows;
    resetTrainStorage();
    refreshCategoricalTiers();
    ownedTestValues.clear();
    // gather what the parent serves raw; a column it does not is left
    // ungathered, so the factory refuses the designation.
    // rawColumnsToGather index the view's columns, read from their parent map
    std::vector<double> scratch;
    for (size_t k = 0; k < numRawColumnsToGather; ++k) {
      size_t parentColumnIndex = parentColumns[rawColumnsToGather[k]];
      if (!parent.servesRawColumn(parentColumnIndex)) continue;
      const double* parentColumn = parent.rawColumn(parentColumnIndex, scratch);
      size_t slot = gatheredRawColumns.size();
      gatheredRawColumns.push_back(rawColumnsToGather[k]);
      gatheredRawValues.resize(gatheredRawValues.size() + numRows);
      gatheredRawTestValues.resize(gatheredRawTestValues.size() + numTestRows);
      double* values = gatheredRawValues.data() + slot * numRows;
      for (size_t i = 0; i < numRows; ++i)
        values[i] = parentColumn[rows[i]];
      double* testValues = gatheredRawTestValues.data() + slot * numTestRows;
      for (size_t i = 0; i < numTestRows; ++i)
        testValues[i] = parentColumn[testRows[i]];
    }
    for (size_t j = 0; j < numPredictors; ++j) {
      xint_t missingCode = splitsBySubset(j)
        ? missingCategoryCode(categoryCounts[j]) : naCode;
      xint_t* column = train.codes.data() + j * numRows;
      for (size_t i = 0; i < numRows; ++i) {
        column[i] = parent.codeAt(parentColumns[j], rows[i]);
        if (column[i] == missingCode) hasMissing[j] = 1;
      }
      noteCodes(j);
    }
    // views densify their test codes too: dense per-column codes gathered
    // from the parent's storage-aware codeAt, no sparse test slots
    numTestObservations = numTestRows;
    test.codes.resize(numTestRows * numPredictors);
    test.codeOffsets.resize(numPredictors);
    for (size_t j = 0; j < numPredictors; ++j)
      test.codeOffsets[j] = j * numTestRows;
    test.sources.assign(numPredictors, ColumnSource{});
    test.sparseColumns.clear();
    clearTestCscSources();
    for (size_t j = 0; j < numPredictors; ++j) {
      xint_t* column = test.codes.data() + j * numTestRows;
      for (size_t i = 0; i < numTestRows; ++i)
        column[i] = parent.codeAt(parentColumns[j], testRows[i]);
    }
    testOffset = nullptr;
    testOffsetFollows = false;
    testBases.clear();
  }

  // Mutation. The new raw values arrive as call arguments (a dense build keeps
  // no predictor matrix to write through; a mixed one writes them into its own
  // dense block and a CSC-backed column into its own nonzeros);
  // snapshot/rollback of cutPoints, codes, the gathered leaf raw, and the owned
  // dense raw is the caller's (the sampler's) responsibility. Cut refreshes
  // assume the caller pre-checked quantile feasibility with
  // cutsWouldRemainValid. Views hold no raw source and are refused upstream;
  // dense, CSC, and mixed builds all reach here.
  //
  // The copies below carry no zero-length guard, unlike the ingestion ones.
  // restoreOwnedDenseColumns and restoreColumn cannot run at zero rows at all:
  // the first snapshots nothing when the owned block is empty, the second
  // needs a changed cell to journal. The rest would copy zero bytes from a
  // possibly-null pointer only on a store built with no rows, and build and
  // setData both ACCEPT numObservations == 0 - dbartsData is the only thing
  // that refuses it, and the C entrances offer no way round it, having no
  // create-from-raw-counts and no setData of their own.

  /// Keep a column's owned raw current with the values a mutation installs, so
  /// the re-quantize sources (setCutPoints, state restore) and the
  /// leaf-covariate regather read the live column. denseResident is the one
  /// kind that keeps a raw slice, and every other keeps none by construction
  /// rather than by accident: a dense build re-reads the caller's matrix, a
  /// FACTOR column's cells are the codes themselves, and a CSC-backed column's
  /// slice is rebuilt by its own mutation path. The CODES are never at stake
  /// here - every caller pairs this with the quantize that writes them - and a
  /// gathered leaf covariate is refreshed by that same quantize. The
  /// self-write guard covers the builders and re-quantizes that pass the owned
  /// column back in.
  void writeOwnedDenseColumn(size_t j, const double* column) {
    if (train.sources[j].kind != ColumnSourceKind::denseResident) return;
    double* raw = train.sources[j].residentRaw;
    if (raw == column) return;
    std::memcpy(raw, column, numObservations * sizeof(double));
  }

  /// The one-cell analog, for the per-observation update session.
  void writeOwnedDenseCell(size_t i, size_t j, double value) {
    if (train.sources[j].kind != ColumnSourceKind::denseResident) return;
    train.sources[j].residentRaw[i] = value;
  }

  /// Replace the whole predictor matrix from a borrowed view of
  /// numObservations rows and numPredictors columns, read for the call only:
  /// view column j fills store column j through mutateColumnFromSource.
  void setPredictors(const PredictorSource& source, bool updateCuts) {
    std::vector<double> scratch;
    for (size_t j = 0; j < numPredictors; ++j)
      mutateColumnFromSource(j, source, j, updateCuts, scratch);
  }

  /// The dense spelling: newX is column-major, numObservations x
  /// numPredictors.
  void setPredictors(const double* newX, bool updateCuts) {
    setPredictors(densePredictorSource(newX, numObservations, numPredictors),
                  updateCuts);
  }

  /// Overwrite a subset of columns: view column k, numObservations rows,
  /// fills store column columns[k].
  void setColumns(const PredictorSource& source, const size_t* columns,
                  size_t numColumns, bool updateCuts) {
    std::vector<double> scratch;
    for (size_t k = 0; k < numColumns; ++k)
      mutateColumnFromSource(columns[k], source, k, updateCuts, scratch);
  }

  /// The dense spelling: newColumns is column-major, numObservations x
  /// numColumns.
  void setColumns(const double* newColumns, const size_t* columns,
                  size_t numColumns, bool updateCuts) {
    setColumns(densePredictorSource(newColumns, numObservations, numColumns),
               columns, numColumns, updateCuts);
  }

  /// What an absent row of CSC view column k reads when it fills store column
  /// j: the reference code the view declares where the store splits the column
  /// by level subsets, else 0. The STORE's type decides, not whether the view
  /// declares a reference, so one view reads zeros into a numeric column and
  /// its reference into a categorical one.
  double sourceImplicitValue(size_t j, const PredictorSource& source,
                             size_t k) const {
    return splitsBySubset(j) ? static_cast<double>(source.referenceCodeOf(k))
                             : 0.0;
  }

  /// View column k as source.numRows doubles for a dense consumer: the
  /// view's own column when it holds doubles, else \p scratch, filled by
  /// widening a coded column or materializing a CSC one (implicit value per
  /// sourceImplicitValue). \p scratch is sized only when used.
  const double* denseSourceColumn(size_t j, const PredictorSource& source,
                                  size_t k,
                                  std::vector<double>& scratch) const {
    std::int32_t which = source.sourceOf(k);
    if (which >= 0) {
      DenseColumnValues column = source.denseColumn(k);
      if (!column.isCoded()) return column.values;
      scratch.resize(source.numRows);
      for (size_t i = 0; i < source.numRows; ++i) scratch[i] = column.at(i);
      return scratch.data();
    }
    size_t c = static_cast<size_t>(~which);
    int begin = source.cscColumnPointers[c];
    scratch.resize(source.numRows);
    forEachCscValue({ source.cscValues + begin, source.cscRowIndices + begin,
                      static_cast<size_t>(source.cscColumnPointers[c + 1] -
                                          begin) },
                    sourceImplicitValue(j, source, k), source.numRows,
                    [&](size_t i, double value) { scratch[i] = value; });
    return scratch.data();
  }

  /// cutsWouldRemainValid for view column k filling store column j, read in
  /// its own storage: a CSC column through its entries, never materialized.
  bool cutsWouldRemainValid(size_t j, const PredictorSource& source, size_t k,
                            std::vector<double>& scratch) const {
    std::int32_t which = source.sourceOf(k);
    if (which >= 0)
      return cutsWouldRemainValid(j, denseSourceColumn(j, source, k, scratch));
    size_t c = static_cast<size_t>(~which);
    int begin = source.cscColumnPointers[c];
    return cutsWouldRemainValidCsc(
      j, source.cscValues + begin,
      static_cast<size_t>(source.cscColumnPointers[c + 1] - begin),
      sourceImplicitValue(j, source, k));
  }

  /// Repoint CSC-backed column j's slice at its owned nonzero buffers, so
  /// re-quantization no longer reads the build-time borrow (R's dgCMatrix).
  void repointOwnedSlice(size_t j) {
    train.sources[j].slice = { ownedCscValues[j].data(),
                               ownedCscRows[j].data(),
                               ownedCscValues[j].size() };
  }

  /// Mutate CSC-backed column j from a dense column of numObservations
  /// values: a dense column of a mixed view, or a coded or dense-only view
  /// widened by denseSourceColumn. The nonzero pattern is keyed on the
  /// column's KIND, since that fixes what an implicit row reads: an ordinal
  /// column's implicit rows read a structural zero, so the pattern is
  /// {i : value != 0}; a categorical column's read the reference level's own
  /// level-order code, so the pattern is {i : code != refCode}. Either way a
  /// stored NaN (missing) stays stored (NaN compares unequal to both) and the
  /// minimal pattern a dense equivalent would carry is produced - codes stay
  /// bitwise identical to a dense build of the same values. updateCuts
  /// refreshes the numeric cut grid from the dense column exactly as the
  /// dense path does; a factor column of either kind has no grid to refresh
  /// and keeps its creation-pinned level count. The caller snapshots for
  /// rollback first.
  void mutateCscColumnFromDense(size_t j, const double* column,
                                bool updateCuts) {
    if (updateCuts) refreshCutsForColumn(j, column);

    const double implicitValue = splitsBySubset(j)
      ? static_cast<double>(train.sources[j].refCode) : 0.0;
    std::vector<int> newRows;
    std::vector<double> newValues;
    for (size_t i = 0; i < numObservations; ++i)
      if (column[i] != implicitValue) {
        newRows.push_back(static_cast<int>(i));
        newValues.push_back(column[i]);
      }
    installCscColumn(j, std::move(newRows), std::move(newValues), false);
  }

  /// Mutate CSC-backed column j from one CSC column: \p numNonzero \p rows,
  /// canonical as PredictorSource states, and their \p values, every absent
  /// row reading
  /// \p sourceImplicit. Same pattern rule, codes, missing flag and grid as
  /// mutateCscColumnFromDense over the materialized column. When
  /// sourceImplicit is the store's implicit value, one pass over the entries
  /// drops the explicit implicit-valued ones (stored zeros, -0, a stored
  /// reference); otherwise - a categorical source whose absent rows read
  /// another level - every absent row becomes an entry, one O(n) merge. The
  /// cut refresh reads the installed slice. The caller snapshots for rollback
  /// first.
  void mutateCscColumnFromCsc(size_t j, const int* rows, const double* values,
                              size_t numNonzero, double sourceImplicit,
                              bool updateCuts) {
#ifndef NDEBUG
    // R's build defines NDEBUG, so this is live only in tests/cpp
    for (size_t k = 0; k < numNonzero; ++k)
      assert(rows[k] >= 0 &&
             static_cast<size_t>(rows[k]) < numObservations &&
             (k == 0 || rows[k - 1] < rows[k]));
#endif
    const double implicitValue = splitsBySubset(j)
      ? static_cast<double>(train.sources[j].refCode) : 0.0;
    std::vector<int> newRows;
    std::vector<double> newValues;
    if (sourceImplicit == implicitValue) {
      for (size_t k = 0; k < numNonzero; ++k)
        if (values[k] != implicitValue) {
          newRows.push_back(rows[k]);
          newValues.push_back(values[k]);
        }
    } else {
      size_t k = 0;
      for (size_t i = 0; i < numObservations; ++i) {
        double value = sourceImplicit;
        if (k < numNonzero && static_cast<size_t>(rows[k]) == i)
          value = values[k++];
        if (value != implicitValue) {
          newRows.push_back(static_cast<int>(i));
          newValues.push_back(value);
        }
      }
    }
    installCscColumn(j, std::move(newRows), std::move(newValues), updateCuts);
  }

  /// The two CSC mutation paths' shared tail: take \p newRows and
  /// \p newValues as column j's owned slice, refresh its cut grid from that
  /// slice when \p updateCuts, and re-quantize. When the pattern is unchanged
  /// the nonzero codes re-quantize IN PLACE (rank: nzCodes and zeroCode;
  /// densified: the codes segment); when it changes the rank bitmap and index
  /// REBUILD (O(n / 64 + nnz)). The storage tier (rank vs densified) is fixed
  /// at build and never flips.
  ///
  /// A throw leaves the column as it was: a slice installed without the rank
  /// storage of its rows would have its codes written past that storage's end.
  void installCscColumn(size_t j, std::vector<int>&& newRows,
                        std::vector<double>&& newValues, bool updateCuts) {
    CscColumnSlice& slice = train.sources[j].slice;
    const CscColumnSlice oldSlice = slice;
    bool patternChanged = newRows.size() != oldSlice.numNonzero;
    for (size_t k = 0; !patternChanged && k < newRows.size(); ++k)
      if (newRows[k] != oldSlice.rows[k]) patternChanged = true;

    const CscColumnSlice newSlice = { newValues.data(), newRows.data(),
                                      newRows.size() };
    bool rebuilt = train.columnIsSparse(j) && patternChanged;
    SparseColumnData storage;
    if (rebuilt) storage = rankStorage(newSlice, numObservations);
    if (updateCuts) {
      // the derivation reads the column's slice
      slice = newSlice;
      try {
        refreshCutsForCscColumn(j);
      } catch (...) {
        slice = oldSlice;
        throw;
      }
    }

    ownedCscRows[j] = std::move(newRows);
    ownedCscValues[j] = std::move(newValues);
    cscColumnOwned[j] = 1;
    repointOwnedSlice(j);
    if (rebuilt)
      train.sparseColumns[static_cast<size_t>(train.sources[j].rankSlot)] =
        std::move(storage);
    quantizeColumn(j, {});
  }

  /// A CSC-backed column's rollback record for a transactional mutation: the
  /// pre-change source descriptor (slice pointers, kind, rank slot), the
  /// pre-change rank storage (rank tier) or codes segment (densified tier),
  /// the pre-change owned nonzero buffers, and whether the slice was already
  /// owned. Drives the subset (updatePredictor) transaction; the whole-matrix
  /// transaction snapshots the same state in bulk.
  struct CscColumnRollback {
    ColumnSource source;
    SparseColumnData sparse;
    std::vector<xint_t> denseCodes;
    std::vector<int> ownedRows;
    std::vector<double> ownedValues;
    bool wasOwned = false;
  };

  /// Snapshot CSC-backed column j before a mutation, into rollback.
  void snapshotCscColumn(size_t j, CscColumnRollback& rollback) {
    rollback.source = train.sources[j];
    rollback.wasOwned = cscColumnOwned[j] != 0;
    rollback.ownedRows = ownedCscRows[j];
    rollback.ownedValues = ownedCscValues[j];
    if (train.columnIsSparse(j)) {
      rollback.sparse = train.sparseColumns[
        static_cast<size_t>(train.sources[j].rankSlot)];
    } else {
      const xint_t* col = train.codes.data() + train.codeOffsets[j];
      rollback.denseCodes.assign(col, col + numObservations);
    }
  }

  /// Undo a CSC-backed column's mutation from its rollback record, restoring
  /// the store byte-for-byte (owned slices repoint at the restored buffers,
  /// since a moved-then-restored buffer need not sit at the pre-change
  /// address; a slice that was borrowed keeps the restored R pointer). The
  /// record's buffers move into the store, so it allocates nothing and the
  /// record is spent.
  void restoreCscColumn(size_t j, CscColumnRollback& rollback) noexcept {
    train.sources[j] = rollback.source;
    cscColumnOwned[j] = rollback.wasOwned ? 1 : 0;
    ownedCscRows[j].swap(rollback.ownedRows);
    ownedCscValues[j].swap(rollback.ownedValues);
    if (train.columnIsSparse(j)) {
      std::swap(
        train.sparseColumns[static_cast<size_t>(train.sources[j].rankSlot)],
        rollback.sparse);
    } else {
      std::memcpy(train.codes.data() + train.codeOffsets[j],
                  rollback.denseCodes.data(),
                  numObservations * sizeof(xint_t));
    }
    if (cscColumnOwned[j]) repointOwnedSlice(j);
  }

  /// A transaction's snapshot of the owned dense raw of the columns it touches:
  /// the dense-backed ones among them and their pre-change values, packed
  /// column-major. Per column rather than per block so a per-sweep single-column
  /// update stays O(numObservations) rather than O(numObservations * p).
  struct OwnedDenseRollback {
    std::vector<size_t> columns;
    std::vector<double> values;
  };

  /// Snapshot the owned dense raw of the columns a transaction is about to
  /// write. columns names them (null means every predictor in order, the
  /// whole-matrix convention); non-dense-backed entries and stores with no
  /// owned block record nothing.
  void snapshotOwnedDenseColumns(const size_t* columns, size_t numColumns,
                                 OwnedDenseRollback& rollback) const {
    rollback.columns.clear();
    rollback.values.clear();
    if (ownedDenseValues.empty()) return;
    for (size_t k = 0; k < numColumns; ++k) {
      size_t j = columns != nullptr ? columns[k] : k;
      // only the columns that keep a slice; a factor column keeps none and
      // has no raw write to undo
      if (train.sources[j].kind != ColumnSourceKind::denseResident) continue;
      const double* raw = train.sources[j].residentRaw;
      rollback.columns.push_back(j);
      rollback.values.insert(rollback.values.end(), raw, raw + numObservations);
    }
  }

  /// Undo the raw writes of a rejected transaction, restoring each snapshotted
  /// column in place. The copy is a memcpy, never a buffer swap: every
  /// denseResident source caches a pointer into ownedDenseValues, so relocating
  /// it would dangle them all.
  void restoreOwnedDenseColumns(const OwnedDenseRollback& rollback) {
    for (size_t k = 0; k < rollback.columns.size(); ++k)
      std::memcpy(train.sources[rollback.columns[k]].residentRaw,
                  rollback.values.data() + k * numObservations,
                  numObservations * sizeof(double));
  }

  /// A column's rollback record for a journaled re-quantize: either the
  /// changed cells' pre-change codes, or, once too many cells change, the whole
  /// pre-change column. Exactly one is populated.
  struct ColumnCodeRollback {
    struct Cell { std::uint32_t index; xint_t oldCode; };
    std::vector<Cell> journal;
    std::vector<xint_t> fullColumn;
    bool full = false;
  };

  /// Re-quantize column j from newColumn (refreshing its cuts first when
  /// updateCuts) exactly as setColumns does, but record into rollback only what
  /// a reject must undo: each changed cell's old code, or the whole pre-change
  /// column once more than maxJournal cells change (journaling then stops).
  /// Dense-STORED columns only - the subset transaction routes a CSC-backed one
  /// to the sparse mutation path instead - which includes the dense-backed
  /// columns of a mixed store, whose owned raw this writes through.
  void setColumnJournaled(size_t j, const double* newColumn, bool updateCuts,
                          size_t maxJournal, ColumnCodeRollback& rollback) {
    if (updateCuts) refreshCutsForColumn(j, newColumn);
    writeOwnedDenseColumn(j, newColumn);
    quantizeDenseObserved(train, numObservations, j, newColumn,
                          hasMissing.data(),
      [&](size_t i, const xint_t* column, xint_t code) {
        if (rollback.full || code == column[i]) return;
        rollback.journal.push_back({static_cast<std::uint32_t>(i), column[i]});
        if (rollback.journal.size() > maxJournal) {
          // reconstruct the pre-change column (current cells with the journaled
          // old codes restored) so the journal can be dropped from here on
          rollback.fullColumn.assign(column, column + numObservations);
          for (const ColumnCodeRollback::Cell& cell : rollback.journal)
            rollback.fullColumn[cell.index] = cell.oldCode;
          rollback.journal.clear();
          rollback.full = true;
        }
      });
    noteCodes(j);
    std::int32_t slot = gatheredSlotForColumn(j);
    if (slot >= 0)
      std::memcpy(gatheredRawValues.data() +
                    static_cast<size_t>(slot) * numObservations,
                  newColumn, numObservations * sizeof(double));
  }

  /// Undo a journaled re-quantize, restoring column j's codes from rollback.
  void restoreColumn(size_t j, const ColumnCodeRollback& rollback) {
    assert(!train.columnIsSparse(j));
    xint_t* column = train.codes.data() + train.codeOffsets[j];
    if (rollback.full)
      std::memcpy(column, rollback.fullColumn.data(),
                  numObservations * sizeof(xint_t));
    else
      for (const ColumnCodeRollback::Cell& cell : rollback.journal)
        column[cell.index] = cell.oldCode;
  }

  /// Install view column k into store column j, routed by the two storage
  /// kinds: CSC onto CSC through mutateCscColumnFromCsc, never densified;
  /// dense onto CSC through mutateCscColumnFromDense; anything onto a dense
  /// column through the dense path, a CSC or coded view column first widened
  /// into \p scratch by denseSourceColumn. A non-null \p journal takes the
  /// journaled dense path; a CSC-backed column ignores it, its caller having
  /// snapshotted it whole. Cut refreshes assume the caller prechecked with
  /// cutsWouldRemainValid.
  void mutateColumnFromSource(size_t j, const PredictorSource& source,
                              size_t k, bool updateCuts,
                              std::vector<double>& scratch,
                              ColumnCodeRollback* journal = nullptr) {
    std::int32_t which = source.sourceOf(k);
    if (which < 0 && columnIsCscBacked(j)) {
      size_t c = static_cast<size_t>(~which);
      int begin = source.cscColumnPointers[c];
      mutateCscColumnFromCsc(
        j, source.cscRowIndices + begin, source.cscValues + begin,
        static_cast<size_t>(source.cscColumnPointers[c + 1] - begin),
        sourceImplicitValue(j, source, k), updateCuts);
      return;
    }
    const double* column = denseSourceColumn(j, source, k, scratch);
    if (columnIsCscBacked(j)) {
      mutateCscColumnFromDense(j, column, updateCuts);
      return;
    }
    if (journal != nullptr) {
      setColumnJournaled(j, column, updateCuts, numObservations / 4, *journal);
      return;
    }
    if (updateCuts) refreshCutsForColumn(j, column);
    writeOwnedDenseColumn(j, column);
    quantizeColumn(j, column);
  }

  /// Overwrite a single cell's code against existing cuts, refreshing the owned
  /// dense raw and the gathered raw copy of a leaf-covariate column. A missing
  /// value raises the column's flag, as every write does, and so does a code
  /// that differs from the other rows'; a factor's level counts as seen.
  void setCell(size_t i, size_t j, double value) {
    assert(!train.columnIsSparse(j));
    writeOwnedDenseCell(i, j, value);
    xint_t& held = train.codes[train.codeOffsets[j] + i];
    const xint_t code = codeFor(j, value);
    // while the flag is down the other rows hold the code this one held
    if (code != held && numObservations > 1) hasVaried[j] = 1;
    held = code;
    if (isNA(value)) hasMissing[j] = 1;
    else if (isFactor(j)) maskSetBit(levelsSeen[j].data(), code);
    markNeighborBesideMissing(j);
    std::int32_t slot = gatheredSlotForColumn(j);
    if (slot >= 0)
      gatheredRawValues[static_cast<size_t>(slot) * numObservations + i] =
        value;
  }

  /// Installs numeric column j's grid and weights from \p supplied, which
  /// supplies the column.
  void installSuppliedGrid(size_t j, const SuppliedCutGrid& supplied) {
    const std::vector<double>& points = (*supplied.points)[j];
    cutPoints[j] = points;
    numCuts[j] = static_cast<std::uint32_t>(points.size());
    if (supplied.mass != nullptr) cutMass[j] = (*supplied.mass)[j];
    else cutMass[j].clear();
  }

  /// Whole-data replacement: the training side ingested again from \p source,
  /// new values for the same predictors in whatever storage it gives each and
  /// at its own number of rows, and any test rows dropped. Under
  /// replacement.grid derive, threshold cuts are rebuilt from scratch, at
  /// replacement.maxNumCuts and useQuantiles where given, so a column's count
  /// may change and the caller remaps existing splits onto the new grid; under
  /// keep every grid and its weights stay and the new values are quantized on
  /// them; under supply a numeric column replacement.suppliedGrid gives takes
  /// that grid and its weights, and every other column derives. A factor
  /// column's level count stays fixed whichever kind it is. The missing-value
  /// flags carry over, raised further by the new values: the store is the same
  /// sampler's, and its trees keep their directions. Whether a column has varied
  /// and which levels were seen are read from the new rows and from
  /// replacement.varied and levelsSeen, what the caller recorded of them.
  /// gatherColumns is build's, the designation of the leaves that read this
  /// store.
  ///
  /// False REFUSES the replacement: some cell of a factor column is not a
  /// level code of that column's table (levelCodesAreValid).
  ///
  /// The replacement is ingested into a store of its own, which moves in once
  /// it is whole, so a refusal or a throw leaves this one as it was.
  [[nodiscard]] bool setData(const PredictorSource& source,
                             const DataReplacement& replacement = {},
                             const size_t* gatherColumns = nullptr,
                             size_t numGatherColumns = 0) {
    if (!levelCodesAreValid(source)) return false;
    ColumnStore next;
    next.numPredictors = numPredictors;
    next.sparseDensityCutoff = sparseDensityCutoff;
    next.types = types;
    next.categoryCounts = categoryCounts;
    next.cutPoints = cutPoints;
    next.numCuts = numCuts;
    next.cutMass = cutMass;
    if (replacement.maxNumCuts != nullptr) {
      next.requestedNumCuts.assign(replacement.maxNumCuts,
                                   replacement.maxNumCuts + numPredictors);
      next.useQuantiles = replacement.useQuantiles;
    } else {
      next.requestedNumCuts = requestedNumCuts;
      next.useQuantiles = useQuantiles;
    }
    const bool supplies = replacement.grid == DerivedValueChoice::supply;
    if (!next.ingest(source, gatherColumns, numGatherColumns,
                     [&](size_t j, DenseColumnValues column) {
                       if (replacement.grid == DerivedValueChoice::keep)
                         return true;
                       if (!supplies || types[j] != ColumnKind::numeric ||
                           !replacement.suppliedGrid.suppliesColumn(j))
                         return next.buildCutsForColumn(j, column, true);
                       next.installSuppliedGrid(j, replacement.suppliedGrid);
                       return true;
                     }))
      return false;
    for (size_t j = 0; j < numPredictors; ++j)
      next.hasMissing[j] |= hasMissing[j];
    raiseFlags(next.hasVaried, replacement.varied);
    next.raiseLevelsSeen(replacement.levelsSeen);
    *this = std::move(next);
    return true;
  }

  /// Dense convenience spelling: a plain column-major matrix of \p n rows,
  /// every grid derived again.
  [[nodiscard]] bool setData(const double* x, size_t n) {
    return setData(densePredictorSource(x, n, numPredictors));
  }

  /// Dense-stored columns only; rank columns have no contiguous codes.
  const xint_t* column(size_t variable) const { return train.column(variable); }

  bool columnIsSparse(size_t variable) const {
    return train.columnIsSparse(variable);
  }
  const SparseColumnData& sparseColumn(size_t variable) const {
    return train.sparseColumn(variable);
  }
  /// Storage-aware single-code access (tree descent, restore validation).
  xint_t codeAt(size_t variable, size_t i) const {
    return train.codeAt(variable, i);
  }
};

/// Temporarily install a donor cut grid over a store's ordinal columns for a
/// structural tree rebuild, restoring the live grid on scope exit. Only
/// cutPoints, the per-column cut counts and the weights move, the donor grid
/// going in unweighted (a rebuild reads no weight); the quantized observation
/// codes are the live data's and are never touched, so buildFromFlat resolves
/// a donor tree's split values against the donor grid, and a tree built under
/// it must not be partitioned: the codes do not belong to that grid.
/// Categorical columns (empty donor cuts, fixed category counts) pass through
/// unchanged. A state install and a warm start judge trees recorded on other
/// points this way (Sampler::setState, Sampler::installForests); the caller
/// guarantees donorCutPoints has one entry per predictor, matching the store's
/// categorical/ordinal split column for column.
class ScopedCutGrid {
public:
  // Copy and swap: the donor grid is built in the members first, so a throw
  // leaves the store untouched; the swaps then install it and hold the live
  // grid without allocating.
  ScopedCutGrid(ColumnStore& store,
                const std::vector<std::vector<double>>& donorCutPoints)
      : store_(store), savedCutPoints_(donorCutPoints),
        savedNumCuts_(store.numCuts), savedCutMass_(store.numPredictors) {
    for (size_t j = 0; j < store_.numPredictors; ++j)
      if (store_.splitsByThreshold(j))
        savedNumCuts_[j] =
          static_cast<std::uint32_t>(donorCutPoints[j].size());
    store_.cutPoints.swap(savedCutPoints_);
    store_.numCuts.swap(savedNumCuts_);
    store_.cutMass.swap(savedCutMass_);
  }
  ~ScopedCutGrid() {
    store_.cutPoints = std::move(savedCutPoints_);
    store_.numCuts = std::move(savedNumCuts_);
    store_.cutMass = std::move(savedCutMass_);
  }
  ScopedCutGrid(const ScopedCutGrid&) = delete;
  ScopedCutGrid& operator=(const ScopedCutGrid&) = delete;

private:
  ColumnStore& store_;
  std::vector<std::vector<double>> savedCutPoints_;
  std::vector<std::uint32_t> savedNumCuts_;
  std::vector<std::vector<double>> savedCutMass_;
};

}  // namespace bartcore

#endif  // BARTCORE_DATA_HPP
