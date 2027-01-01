#ifndef BARTCORE_ROWPASS_HPP
#define BARTCORE_ROWPASS_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include "compiler.hpp"
#include "data.hpp"

/// \file
/// A pass over the rows, put together from a value and what is done with it.
///
/// forEachRow() forms a row's value and hands it to each consumer in turn:
///
///     forEachRow<float>(n, ResidualRolled{resid, fit, previousFit},
///                       StoreRow{resid}, AddToNode{LeafOfRow{leafOf}, ...});
///
/// A value is called with a row and a consumer with a row, its Lane and the
/// value. Neither runs a loop: forEachBatch() is the only loop and the only
/// unroll.
///
/// AddToNode is the only way a row joins a node's sums, in a pass over every
/// row, in sumRows() over the rows of one leaf and in sumSplit() over those of
/// two alike, so a node's sums are the same to the bit whichever takes them. A
/// linear leaf's sums are other ones, with consumers of their own
/// (linear_sums.hpp).
///
/// The passes are some tens of small calls deep and run once a row: one call
/// left standing puts the batch on the stack and up to doubles the pass's time,
/// so each is inlined whatever its size.

namespace bartcore {

/// Covers rows [first, end) in order, Width at a time, first being a multiple
/// of Width. body is called with a batch's first row and the
/// std::index_sequence of its lanes, and does for row first + lane whatever it
/// does, as a pack expansion over the lanes. The end % Width last rows are
/// lanes 0, 1, ... of the batch they begin, one call a lane: a row's lane is
/// its number modulo Width in every call, and known when the call is compiled.
template <std::size_t Width, typename Body>
BARTCORE_ALWAYS_INLINE inline void forEachBatch(std::size_t first,
                                                std::size_t end,
                                                const Body& body) {
  for ( ; end - first >= Width; first += Width)
    body(first, std::make_index_sequence<Width>{});
  [&]<std::size_t... lane>(std::index_sequence<lane...>)
    BARTCORE_ALWAYS_INLINE {
    (void) ((first + lane < end &&
             (body(first, std::index_sequence<lane>{}), true)) &&
            ...);
  }(std::make_index_sequence<Width>{});
}

/// The batch a consumer fixes, as its static member batch, because its result
/// or its speed depends on it; 0 for one that takes rows however they come.
template <typename Consume>
constexpr std::size_t fixedBatch() {
  if constexpr (requires { Consume::batch; }) return Consume::batch;
  else return 0;
}

/// The batch of a pass over the given consumers: the one they fix, and
/// otherwise four, a choice of speed alone.
template <typename... Consume>
constexpr std::size_t passBatch() {
  constexpr std::size_t fixed =
    std::max({std::size_t(0), fixedBatch<Consume>()...});
  static_assert(
    ((fixedBatch<Consume>() == 0 || fixedBatch<Consume>() == fixed) && ...),
    "two consumers of one pass fix different batches");
  return fixed != 0 ? fixed : 4;
}

/// How many rows a consumer takes before its endBlock() is called, as its static
/// member block; 0 for one that has nothing to end.
template <typename Consume>
constexpr std::size_t fixedBlock() {
  if constexpr (requires { Consume::block; }) return Consume::block;
  else return 0;
}

/// A row's place in its batch, known at compile time.
template <std::size_t Index>
using Lane = std::integral_constant<std::size_t, Index>;

/// Whether a value or a consumer of a pass has an overBatch() for \p Width rows,
/// which gives one that has read what they share. One made of others has it
/// where they do.
template <typename ByRow, std::size_t Width>
concept ReadsBatch = requires(const ByRow& byRow, std::size_t first) {
  byRow.template overBatch<Width>(first);
};

/// \p byRow as the \p Width rows from \p first on read it: what its overBatch()
/// gives, and itself where it has none (ReadsBatch).
template <std::size_t Width, typename ByRow>
BARTCORE_ALWAYS_INLINE inline decltype(auto) overBatch(const ByRow& byRow,
                                                       std::size_t first) {
  if constexpr (ReadsBatch<ByRow, Width>)
    return byRow.template overBatch<Width>(first);
  else
    return (byRow);
}

/// Forms value(i) for every row i of [0, n), converts it to Stored, and calls
/// consume(i, lane, stored) for each consumer, lane being the row's Lane. The
/// first consumer takes every row of a batch, then the next.
///
/// A consumer never sees the value before its conversion. Sums taken here are
/// then of the numbers a later read of the stored rows finds, which is what
/// lets a tree move compare the two.
///
/// Every value of a batch is formed before any is consumed. No compiler emits
/// a hardware gather for mu[leaf[i]] at -O2, but over a batch formed first gcc
/// and clang pair the loads and the arithmetic. It also makes a consumer free
/// to write the array the values are read from, since a row's value reads no
/// row but its own.
///
/// What the value and the consumers read once a batch (overBatch()) they read
/// before any of it is written, so what two of them share is loaded once.
///
/// Where a consumer has a block (fixedBlock()), the rows are taken that many at
/// a time from row 0, and its endBlock() is called after each block, the last
/// and shorter one too.
template <typename Stored, typename RowValue, typename... Consume>
BARTCORE_ALWAYS_INLINE inline void forEachRow(std::size_t n,
                                              const RowValue& value,
                                              const Consume&... consume) {
  const auto takeBatch =
    [&]<std::size_t... lane>(std::size_t first, std::index_sequence<lane...>)
      BARTCORE_ALWAYS_INLINE {
    constexpr std::size_t firstLane = std::min({lane...});
    constexpr std::size_t numLanes = sizeof...(lane);
    [&](const auto& batchValue, const auto&... batchConsume)
      BARTCORE_ALWAYS_INLINE {
      const Stored values[numLanes] = {
        static_cast<Stored>(batchValue(first + lane))...};
      const auto eachLane = [&](const auto& consumer) BARTCORE_ALWAYS_INLINE {
        (consumer(first + lane, Lane<lane>{}, values[lane - firstLane]), ...);
      };
      (eachLane(batchConsume), ...);
    }(overBatch<numLanes>(value, first), overBatch<numLanes>(consume, first)...);
  };
  constexpr std::size_t batch = passBatch<Consume...>();
  constexpr std::size_t block =
    std::max({std::size_t(0), fixedBlock<Consume>()...});
  if constexpr (block == 0) {
    forEachBatch<batch>(0, n, takeBatch);
  } else {
    static_assert(block % batch == 0, "a block is of whole batches");
    const auto endBlock = [](const auto& consumer) BARTCORE_ALWAYS_INLINE {
      if constexpr (fixedBlock<std::decay_t<decltype(consumer)>>() != 0) {
        static_assert(fixedBlock<std::decay_t<decltype(consumer)>>() == block,
                      "two consumers of one pass fix different blocks");
        consumer.endBlock();
      }
    };
    for (std::size_t first = 0; first < n; first += block) {
      forEachBatch<batch>(first, std::min(first + block, n), takeBatch);
      (endBlock(consume), ...);
    }
  }
}

// ---- the value of a row ----------------------------------------------------

/// One tree's fit by row, gathered from its leaf values, leafOf(i) being row
/// i's node. numNodes is mu's length: a map that outran its table reads stale
/// capacity, which no sanitizer here sees, hence the assert.
template <typename LeafOf, typename Value = double>
struct GatheredFit {
  const Value* mu;
  LeafOf leafOf;
  std::size_t numNodes;

  BARTCORE_ALWAYS_INLINE Value operator()(std::size_t i) const {
    const std::size_t leaf = leafOf(i);
    assert(leaf < numNodes);
    return mu[leaf];
  }

  template <std::size_t Width>
    requires ReadsBatch<LeafOf, Width>
  BARTCORE_ALWAYS_INLINE auto overBatch(std::size_t first) const {
    return bartcore::GatheredFit{mu, bartcore::overBatch<Width>(leafOf, first),
                                 numNodes};
  }
};
template <typename LeafOf, typename Value>
GatheredFit(const Value*, LeafOf, std::size_t) -> GatheredFit<LeafOf, Value>;

/// One tree's fit by row, read from the dense slab.
struct DenseFit {
  const double* fits;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    return fits[i];
  }
};

/// A tree's fit as a pass over values held as Held reads it: itself in double.
template <typename Held>
struct PassFit {
  template <typename Fit>
  BARTCORE_ALWAYS_INLINE Fit of(const Fit& fit) {
    return fit;
  }
};

/// In single precision it is read from a copy of its leaf values, made by of()
/// and good until the next.
template <>
struct PassFit<float> {
  std::vector<float> mu;

  template <typename LeafOf>
  BARTCORE_ALWAYS_INLINE auto of(const GatheredFit<LeafOf>& fit) {
    mu.assign(fit.mu, fit.mu + fit.numNodes);
    return GatheredFit{mu.data(), fit.leafOf, fit.numNodes};
  }
};

/// What is held for a row, as it is.
template <typename Held>
struct HeldValue {
  const Held* held;

  BARTCORE_ALWAYS_INLINE Held operator()(std::size_t i) const {
    return held[i];
  }
};
template <typename Held>
HeldValue(const Held*) -> HeldValue<Held>;

/// The one value of a leaf, whatever the row.
struct ConstantFit {
  double value;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t) const { return value; }
};

/// What is held for a row with the fits of N trees folded into it in order,
/// ((held op fit) op fit) op ..., Op being the operation.
template <typename Op, typename Fit, std::size_t N>
struct Folded {
  const double* held;
  std::array<Fit, N> fits;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    return [&]<std::size_t... tree>(std::index_sequence<tree...>)
             BARTCORE_ALWAYS_INLINE {
      double value = held[i];
      ((value = Op{}(value, fits[tree](i))), ...);
      return value;
    }(std::make_index_sequence<N>{});
  }

  template <std::size_t Width>
    requires ReadsBatch<Fit, Width>
  BARTCORE_ALWAYS_INLINE auto overBatch(std::size_t first) const {
    using BatchFit =
      std::decay_t<decltype(bartcore::overBatch<Width>(fits[0], first))>;
    return [&]<std::size_t... tree>(std::index_sequence<tree...>)
             BARTCORE_ALWAYS_INLINE {
      return Folded<Op, BatchFit, N>{
        held, {bartcore::overBatch<Width>(fits[tree], first)...}};
    }(std::make_index_sequence<N>{});
  }
};

/// The response less what is held against it, plus one tree's fit: the first
/// tree's residual where the total fit is held, and the new total fit where
/// the last tree's residual is.
template <typename Held, typename Fit>
struct ResponseLess {
  const double* y;
  const Held* held;
  Fit fit;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    return y[i] - static_cast<double>(held[i]) + fit(i);
  }

  template <std::size_t Width>
    requires ReadsBatch<Fit, Width>
  BARTCORE_ALWAYS_INLINE auto overBatch(std::size_t first) const {
    return bartcore::ResponseLess{y, held,
                                  bartcore::overBatch<Width>(fit, first)};
  }
};
template <typename Held, typename Fit>
ResponseLess(const double*, const Held*, Fit) -> ResponseLess<Held, Fit>;

/// A later tree's residual: the one before it, with this tree's old fit
/// admitted and the previous tree's new fit retired, in single precision where
/// the residual and the fits all are and else in double.
template <typename Held, typename Fit>
struct ResidualRolled {
  const Held* resid;
  Fit fit;
  Fit previousFit;

  BARTCORE_ALWAYS_INLINE auto operator()(std::size_t i) const {
    return resid[i] + (fit(i) - previousFit(i));
  }

  template <std::size_t Width>
    requires ReadsBatch<Fit, Width>
  BARTCORE_ALWAYS_INLINE auto overBatch(std::size_t first) const {
    return bartcore::ResidualRolled{
      resid, bartcore::overBatch<Width>(fit, first),
      bartcore::overBatch<Width>(previousFit, first)};
  }
};
template <typename Held, typename Fit>
ResidualRolled(const Held*, Fit, Fit) -> ResidualRolled<Held, Fit>;

/// A variance tree's square: the one before it, with this tree's old factor
/// admitted and the previous tree's new factor retired, whose inverse is given.
template <typename Fit, typename PreviousInverse>
struct SquareRolled {
  const double* squares;
  Fit factor;
  PreviousInverse previousInverse;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    return squares[i] * (factor(i) * previousInverse(i));
  }

  template <std::size_t Width>
    requires ReadsBatch<Fit, Width>
  BARTCORE_ALWAYS_INLINE auto overBatch(std::size_t first) const {
    return bartcore::SquareRolled{
      squares, bartcore::overBatch<Width>(factor, first),
      bartcore::overBatch<Width>(previousInverse, first)};
  }
};
template <typename Fit, typename PreviousInverse>
SquareRolled(const double*, Fit, PreviousInverse)
  -> SquareRolled<Fit, PreviousInverse>;

// ---- what is done with it --------------------------------------------------

/// Writes a row's value.
template <typename Stored>
struct StoreRow {
  Stored* out;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t,
                                         Stored value) const {
    out[i] = value;
  }
};
template <typename Stored>
StoreRow(Stored*) -> StoreRow<Stored>;

/// Adds a row's value to what is held for it.
struct AddRow {
  double* held;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t,
                                         double value) const {
    held[i] += value;
  }
};

/// Subtracts a row's value from what is held for it.
struct SubtractRow {
  double* held;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t,
                                         double value) const {
    held[i] -= value;
  }
};

/// Folds the fits of trees 0 to \p numTrees - 1 into \p held, a value a row for
/// \p numRows rows, in tree order: ((held op fit) op fit) op ..., Op being the
/// operation. fitOf(t) is tree t's fit by row, of one type for every tree.
///
/// Four trees are taken a pass over the rows, which keeps that order exactly
/// and reads and writes what is held a quarter as often.
template <typename Op, typename FitOf>
void foldFits(std::size_t numTrees, std::size_t numRows, const FitOf& fitOf,
              double* held) {
  using Fit = decltype(fitOf(std::size_t(0)));
  std::size_t t = 0;
  for ( ; t + 4 <= numTrees; t += 4)
    forEachRow<double>(
      numRows,
      Folded<Op, Fit, 4>{held,
                         {fitOf(t), fitOf(t + 1), fitOf(t + 2), fitOf(t + 3)}},
      StoreRow{held});
  for ( ; t < numTrees; ++t)
    forEachRow<double>(numRows, Folded<Op, Fit, 1>{held, {fitOf(t)}},
                       StoreRow{held});
}

/// What is summed over a node's rows: z, the rows unweighted; w and w z; or
/// w z alone, where the node's sum of w is known.
enum class LeafSum { response, weightAndResponse, weightedResponse };

/// The rows' weights as a kind of sum takes them.
template <LeafSum kind, typename Value = double>
struct RowWeights {
  const Value* values;
  static constexpr double unit = 1.0;

  BARTCORE_ALWAYS_INLINE Value operator[](std::size_t i) const {
    return values[i];
  }
};

/// None for LeafSum::response, whose sum of w is the row count.
template <typename Value>
struct RowWeights<LeafSum::response, Value> {
  static constexpr double unit = 1.0;
};

/// The weights in single precision, \c unit being what a value of 1 stands for
/// (PassWeights).
template <LeafSum kind>
  requires(kind != LeafSum::response)
struct RowWeights<kind, float> {
  const float* values;
  double unit;

  BARTCORE_ALWAYS_INLINE float operator[](std::size_t i) const {
    return values[i];
  }
};

/// The rows' weights for any kind of sum (withRowWeights): a value a row, null
/// where each counts as one, and what a value of 1 stands for, a power of two.
template <typename Value>
struct HeldWeights {
  const Value* values = nullptr;
  double unit = 1.0;

  /// The same for one kind, which is LeafSum::response where they are null.
  template <LeafSum kind>
  RowWeights<kind, Value> as() const {
    if constexpr (kind == LeafSum::response) return {};
    else if constexpr (std::is_same_v<Value, float>) return {values, unit};
    else return {values};
  }
};

/// The rows' weights as sums of values held as Held read them: assign() takes
/// them, null or not, whenever they may have changed. In double they are the
/// weights themselves, borrowed.
template <typename Held>
class PassWeights {
public:
  void assign(const double* weights, std::size_t) { values_ = weights; }

  HeldWeights<Held> get() const { return {values_}; }

private:
  const Held* values_ = nullptr;
};

/// In single precision they are a copy, in units of the power of two at or below
/// the largest: no product or sum of a block then overflows, whatever the
/// weights' scale, and the unit itself rounds nothing.
template <>
class PassWeights<float> {
public:
  void assign(const double* weights, std::size_t n) {
    if (weights == nullptr) {
      values_.clear();
      return;
    }
    double largest = 0.0;
    for (std::size_t i = 0; i < n; ++i) largest = std::max(largest, weights[i]);
    int exponent = 0;
    std::frexp(largest, &exponent);
    unit_ = std::ldexp(1.0, exponent - 1);
    values_.resize(n);
    std::transform(weights, weights + n, values_.begin(),
                   [perUnit = 1.0 / unit_](double w) {
                     return static_cast<float>(w * perUnit);
                   });
  }

  HeldWeights<float> get() const {
    return {values_.empty() ? nullptr : values_.data(), unit_};
  }

private:
  std::vector<float> values_;
  double unit_ = 1.0;
};

/// Calls body with the RowWeights weights names, unweighted where it is null:
/// the one place a null pointer stands for unit weights. The sums body takes are
/// in the precision the weights are given in.
template <typename Value, typename Body>
BARTCORE_ALWAYS_INLINE inline decltype(auto)
withRowWeights(const HeldWeights<Value>& weights, Body&& body) {
  if (weights.values == nullptr)
    return body(weights.template as<LeafSum::response>());
  return body(weights.template as<LeafSum::weightAndResponse>());
}
template <typename Body>
BARTCORE_ALWAYS_INLINE inline decltype(auto)
withRowWeights(const double* weights, Body&& body) {
  return withRowWeights(HeldWeights<double>{weights},
                        std::forward<Body>(body));
}

/// How many sums a node's rows are spread over, by the type z is held in.
///
/// The number is part of the draws, so the reference build, whose draws are
/// compared between processors, takes one everywhere. Elsewhere it is a choice
/// of speed: an add waits for the last add into the same sum.
template <typename Held>
inline constexpr std::size_t sumsPerNode =
#if defined(__aarch64__) || defined(DBARTS_REFERENCE_BUILD)
  8;
#else
  std::is_same_v<Held, float> ? 8 : 4;
#endif

/// sum + w * z, rounded once where the processor has an instruction for it and
/// twice where it does not. Left as an expression, each loop would have it
/// rounded the way its compiler vectorized it, and two loops over the same rows
/// would disagree in the last digit.
template <typename Real>
BARTCORE_ALWAYS_INLINE inline Real addProduct(Real sum, Real w, Real z) {
#if defined(__FP_FAST_FMA) || defined(__FMA__)
  return std::fma(w, z, sum);
#else
  return sum + w * z;
#endif
}

/// The number of nodes of a NodeSums that is told it when it is reset.
inline constexpr std::size_t anyNumNodes = 0;

/// How many rows are summed in single precision before the sums are added to
/// totals in double: few enough that what they round away stays far below the
/// rows' own noise, and enough that a tree of many leaves ends few blocks.
inline constexpr std::size_t singleSumRows = 2048;

/// Whether a tree's sums of values held as Held are in single precision, by
/// blocks of singleSumRows rows. A node's then part from those of its children
/// added together by enough to move a score, and what compares the two goes by
/// this.
template <typename Held>
inline constexpr bool sumsInSingle = std::is_same_v<Held, float>;

/// What the rows of one leaf come to: sum w and sum w z.
struct RowSums {
  double weight = 0.0;
  double response = 0.0;
};

/// A node's \p numSums sums added together: ((s0 + s1) + s2) + ..., in double,
/// sumAt(s) being sum s.
template <std::size_t numSums, typename SumAt>
double addInTurn(const SumAt& sumAt) {
  double result = sumAt(0);
  for (std::size_t s = 1; s < numSums; ++s) result += sumAt(s);
  return result;
}

/// The sums of each node of a tree that a kind takes, each spread over numSums
/// sums that are added together at the end.
///
/// The order of summation is part of the draws, and it is one order for every
/// loop, processor and set of leaves: row i goes to sum number i % numSums of
/// its node, a sum takes its rows in ascending order, and a node's sums are
/// added in turn (addInTurn), in double whatever Real the sums are held in.
/// What takes rows in another order, or spreads them by their place in a list,
/// changes the draws.
///
/// Sums held in float are of one block of rows, rows 0 to block - 1 being the
/// first: what takes the rows ends each (endBlock()), which adds its sums to
/// totals in double, and a node's sums are those totals.
///
/// The one leaf off the rule is that of an accepted death, whose sums are its
/// two children's added together (Tree::orphanChildren) until the next pass.
///
/// A node's sum of w and of w z share one slot, so a row finds its slot once
/// for both: held apart, the compiler cannot tell that two have the same
/// layout.
template <LeafSum kind, std::size_t numSums,
          std::size_t numFixedNodes = anyNumNodes, typename Real = double>
class NodeSums {
  static constexpr bool anyNumber = numFixedNodes == anyNumNodes;
  static constexpr bool inBlocks = sumsInSingle<Real>;

public:
  using Value = Real;
  static constexpr std::size_t count = numSums;
  static constexpr std::size_t block = inBlocks ? singleSumRows : 0;

  /// Zeroes the sums of a tree of numNodes nodes, \p leaves being those its rows
  /// are in, which are to outlive the pass: endBlock() goes over them.
  void reset(std::size_t numNodes,
             [[maybe_unused]] std::span<const std::int32_t> leaves)
    requires(anyNumber)
  {
    numNodes_ = numNodes;
    slots_.assign(numSums * numNodes, Slot{});
    if constexpr (inBlocks) {
      totals_.ofNode.assign(numNodes, RowSums{});
      totals_.leaves = leaves;
    }
  }

  /// Adds a row of response z.
  BARTCORE_ALWAYS_INLINE void add(std::size_t sum, std::size_t node, Real z)
    requires(kind == LeafSum::response)
  {
    slots_[sum * numNodes() + node].response += z;
  }
  /// Adds a row of response z and weight w.
  BARTCORE_ALWAYS_INLINE void add(std::size_t sum, std::size_t node, Real z,
                                  Real w)
    requires(kind != LeafSum::response)
  {
    Slot& slot = slots_[sum * numNodes() + node];
    slot.response = addProduct(slot.response, w, z);
    if constexpr (kind == LeafSum::weightAndResponse) slot.weight += w;
  }

  /// Gives a node the \c count sums a loop of its own has taken of its rows, in
  /// the order add() spreads them, in place of those held.
  void set(std::size_t node, const Real* response, const Real* weight) {
    for (std::size_t s = 0; s < numSums; ++s) {
      Slot& slot = slots_[s * numNodes() + node];
      slot.response = response[s];
      if constexpr (kind == LeafSum::weightAndResponse) slot.weight = weight[s];
    }
  }

  /// Adds the block's sums to the totals, \p unit being what a weight of 1
  /// stands for (RowWeights), and zeroes them for the next.
  void endBlock(double unit)
    requires(inBlocks)
  {
    const auto addToTotal = [&](std::size_t node) {
      RowSums& total = totals_.ofNode[node];
      total.response += unit * sumOf(node, &Slot::response);
      if constexpr (kind == LeafSum::weightAndResponse)
        total.weight += unit * sumOf(node, &Slot::weight);
    };
    if constexpr (anyNumber)
      for (const std::int32_t leaf : totals_.leaves)
        addToTotal(static_cast<std::size_t>(leaf));
    else
      for (std::size_t node = 0; node < numFixedNodes; ++node) addToTotal(node);
    std::fill(slots_.begin(), slots_.end(), Slot{});
  }

  /// A node's sum of z, or of w z.
  double response(std::size_t node) const {
    if constexpr (inBlocks) return totals_.ofNode[node].response;
    else return sumOf(node, &Slot::response);
  }

  /// A node's sum of w.
  double weight(std::size_t node) const
    requires(kind == LeafSum::weightAndResponse)
  {
    if constexpr (inBlocks) return totals_.ofNode[node].weight;
    else return sumOf(node, &Slot::weight);
  }

private:
  struct ResponseSlot {
    Real response = 0;
  };
  struct WeightedSlot {
    Real response = 0;
    Real weight = 0;
  };
  using Slot = std::conditional_t<kind == LeafSum::weightAndResponse,
                                  WeightedSlot, ResponseSlot>;
  struct Totals {
    std::conditional_t<anyNumber, std::vector<RowSums>,
                       std::array<RowSums, numFixedNodes>> ofNode{};
    std::span<const std::int32_t> leaves;  // unread where the number is fixed
  };
  struct NoTotals {};

  std::size_t numNodes() const {
    if constexpr (anyNumber) return numNodes_;
    else return numFixedNodes;
  }

  double sumOf(std::size_t node, Real Slot::* sum) const {
    return addInTurn<numSums>([&](std::size_t s) -> double {
      return slots_[s * numNodes() + node].*sum;
    });
  }

  std::conditional_t<anyNumber, std::vector<Slot>,
                     std::array<Slot, numSums * numFixedNodes>> slots_{};
  [[no_unique_address]] std::conditional_t<inBlocks, Totals, NoTotals> totals_;
  std::size_t numNodes_ = numFixedNodes;
};

/// The one node every row is in.
struct SameNode {
  BARTCORE_ALWAYS_INLINE std::size_t operator()(std::size_t) const { return 0; }
};

/// Adds a row's value to the sums of the node nodeOf(i) it is in. The lane is
/// the row's number modulo Sums::count, which a pass knows as it is compiled.
template <typename NodeOf, LeafSum kind, typename Sums>
struct AddToNode {
  static constexpr std::size_t batch = Sums::count;
  static constexpr std::size_t block = Sums::block;

  [[no_unique_address]] NodeOf nodeOf;
  [[no_unique_address]] RowWeights<kind, typename Sums::Value> weights;
  Sums& sums;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t lane,
                                         typename Sums::Value value) const {
    if constexpr (kind == LeafSum::response)
      sums.add(lane, nodeOf(i), value);
    else
      sums.add(lane, nodeOf(i), value, weights[i]);
  }

  void endBlock() const
    requires(block != 0)
  {
    sums.endBlock(weights.unit);
  }

  template <std::size_t Width>
    requires ReadsBatch<NodeOf, Width>
  BARTCORE_ALWAYS_INLINE auto overBatch(std::size_t first) const {
    return bartcore::AddToNode{bartcore::overBatch<Width>(nodeOf, first),
                               weights, sums};
  }
};
template <typename NodeOf, LeafSum kind, typename Value, typename Sums>
AddToNode(NodeOf, RowWeights<kind, Value>, Sums&)
  -> AddToNode<NodeOf, kind, Sums>;

// ---- the sums of a list of rows --------------------------------------------

/// The RowSums of a node that holds numRows rows.
template <LeafSum kind, std::size_t numSums, std::size_t numNodes,
          typename Real>
  requires(kind != LeafSum::weightedResponse)
RowSums rowSumsOf(const NodeSums<kind, numSums, numNodes, Real>& sums,
                  std::size_t node, std::size_t numRows) {
  if constexpr (kind == LeafSum::response)
    return {static_cast<double>(numRows), sums.response(node)};
  else
    return {sums.weight(node), sums.response(node)};
}

/// The end of those of the ascending rows from \p rows to \p end, one at least,
/// that are in the first one's block of \p block rows.
inline const index_t* endOfBlock(const index_t* rows, const index_t* end,
                                 std::size_t block) {
  const std::size_t next = (*rows / block + 1) * block;
  return end[-1] < next ? end : std::lower_bound(rows, end, next);
}

/// Adds n rows of z to an AddToNode's sums: rows[0] to rows[n - 1], which must
/// ascend, or 0 to n - 1 where rows is null. A consumer with a block
/// (fixedBlock()) has each ended after the last of its rows here.
template <typename Held, typename Add>
BARTCORE_ALWAYS_INLINE inline void addRows(const Held* z, const index_t* rows,
                                           std::size_t n, const Add& add) {
  if (rows == nullptr) {
    forEachRow<Held>(n, HeldValue{z}, add);
    return;
  }
  const index_t* const end = rows + n;
  assert(std::is_sorted(rows, end));
  const auto addEach = [&](const index_t* first, const index_t* last)
    BARTCORE_ALWAYS_INLINE {
    for ( ; first != last; ++first) {
      const std::size_t i = *first;
      add(i, i % Add::batch, z[i]);
    }
  };
  constexpr std::size_t block = fixedBlock<Add>();
  if constexpr (block == 0) {
    addEach(rows, end);
  } else {
    while (rows != end) {
      const index_t* const next = endOfBlock(rows, end, block);
      addEach(rows, next);
      add.endBlock();
      rows = next;
    }
  }
}

/// Rows in one list, as addRows() takes them. A sum takes its rows from an
/// object like this one, called with what is to be done with each list and
/// each count, the lists ascending one after another. How a leaf's rows are cut
/// into lists is nothing to its sums, but that no two lists may share a block of
/// singleSumRows rows where the sums are in single precision.
struct OneList {
  const index_t* rows;
  std::size_t n;

  template <typename Take>
  BARTCORE_ALWAYS_INLINE void operator()(const Take& take) const {
    take(rows, n);
  }
};

/// sum w and sum w z over the rows of \p lists, spread over numSums sums, in the
/// precision of the weights.
template <std::size_t numSums, typename Held, LeafSum kind, typename Real,
          typename Lists>
RowSums sumRows(const Held* z, const Lists& lists,
                RowWeights<kind, Real> weights) {
  NodeSums<kind, numSums, 1, Real> sums;
  std::size_t numRows = 0;
  lists([&](const index_t* rows, std::size_t n) BARTCORE_ALWAYS_INLINE {
    addRows(z, rows, n, AddToNode{SameNode{}, weights, sums});
    numRows += n;
  });
  return rowSumsOf(sums, 0, numRows);
}

/// sumRows() over the number of sums z's type takes.
template <typename Held, LeafSum kind, typename Real, typename Lists>
RowSums sumRows(const Held* z, const Lists& lists,
                RowWeights<kind, Real> weights) {
  return sumRows<sumsPerNode<Held>>(z, lists, weights);
}

/// What a split sends to each side: how many rows go left, and the sums of
/// each side's.
struct SplitSums {
  std::size_t numOnLeft;
  RowSums left, right;
};

/// The SplitSums of the rows of \p lists, goesRight(i) saying whether row i
/// goes right: to the bit what sumRows() gives for each side's rows.
template <std::size_t numSums, typename Held, LeafSum kind, typename Real,
          typename Lists, typename GoesRight>
SplitSums sumSplit(const Held* z, const Lists& lists,
                   RowWeights<kind, Real> weights, const GoesRight& goesRight) {
  NodeSums<kind, numSums, 2, Real> sums;
  std::size_t numRows = 0, numOnRight = 0;
  const auto side = [&](std::size_t i) BARTCORE_ALWAYS_INLINE {
    const std::size_t right = goesRight(i) ? 1 : 0;
    numOnRight += right;
    return right;
  };
  lists([&](const index_t* rows, std::size_t n) BARTCORE_ALWAYS_INLINE {
    addRows(z, rows, n, AddToNode{side, weights, sums});
    numRows += n;
  });
  return {numRows - numOnRight, rowSumsOf(sums, 0, numRows - numOnRight),
          rowSumsOf(sums, 1, numOnRight)};
}

/// sumSplit() over the number of sums z's type takes.
template <typename Held, LeafSum kind, typename Real, typename Lists,
          typename GoesRight>
SplitSums sumSplit(const Held* z, const Lists& lists,
                   RowWeights<kind, Real> weights, const GoesRight& goesRight) {
  return sumSplit<sumsPerNode<Held>>(z, lists, weights, goesRight);
}

}  // namespace bartcore

#endif  // BARTCORE_ROWPASS_HPP
