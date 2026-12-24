#ifndef BARTCORE_ROWPASS_HPP
#define BARTCORE_ROWPASS_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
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
///                       StoreRow{resid}, AddToLeaf<LeafSum::response>{...});
///
/// A value is called with a row and a consumer with a row, its Lane and the
/// value. Neither runs a loop: forEachBatch() is the only loop and the only
/// unroll. sumRows() is the same loop over the rows of one leaf. RowWeights
/// says whether rows are weighted, for both.
///
/// The passes are some tens of small calls deep and run once a row: one call
/// left standing puts the batch on the stack and up to doubles the pass's time,
/// so each is inlined whatever its size.

namespace bartcore {

/// Covers rows [0, n) in order, n % Width of them one at a time and the rest
/// Width at a time. body is called with a batch's first row and the
/// std::index_sequence of its lanes, and does for row first + lane whatever it
/// does, as a pack expansion over the lanes.
template <std::size_t Width, typename Body>
BARTCORE_ALWAYS_INLINE inline void forEachBatch(std::size_t n,
                                                const Body& body) {
  std::size_t first = 0;
  for (const std::size_t head = n % Width; first < head; ++first)
    body(first, std::make_index_sequence<1>{});
  for ( ; first < n; first += Width)
    body(first, std::make_index_sequence<Width>{});
}

/// The batch a consumer fixes, as its static member batch, because its result
/// depends on it; 0 for one that takes rows however they come.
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

/// A row's place in its batch, known at compile time: lane index of a batch of
/// width rows. It converts to index.
template <std::size_t Index, std::size_t Width>
struct Lane {
  static constexpr std::size_t index = Index;
  static constexpr std::size_t width = Width;

  constexpr operator std::size_t() const { return Index; }
};

/// Forms value(i) for every row i of [0, n), converts it to Stored, and calls
/// consume(i, lane, stored) for each consumer, lane being the row's Lane. The
/// first consumer takes every row of a batch, then the next.
///
/// A consumer never sees the value before its conversion. Sums taken here
/// then agree with sums a later read of the stored rows gives, which is what
/// lets a tree move compare the two.
///
/// Every value of a batch is formed before any is consumed. No compiler emits
/// a hardware gather for mu[leaf[i]] at -O2, but over a batch formed first gcc
/// and clang pair the loads and the arithmetic. It also makes a consumer free
/// to write the array the values are read from, since a row's value reads no
/// row but its own.
template <typename Stored, typename RowValue, typename... Consume>
BARTCORE_ALWAYS_INLINE inline void forEachRow(std::size_t n,
                                              const RowValue& value,
                                              const Consume&... consume) {
  forEachBatch<passBatch<Consume...>()>(
    n, [&]<std::size_t... lane>(std::size_t first, std::index_sequence<lane...>)
         BARTCORE_ALWAYS_INLINE {
      const std::array<Stored, sizeof...(lane)> values{
        static_cast<Stored>(value(first + lane))...};
      const auto eachLane = [&](const auto& consumer) BARTCORE_ALWAYS_INLINE {
        (consumer(first + lane, Lane<lane, sizeof...(lane)>{}, values[lane]),
         ...);
      };
      (eachLane(consume), ...);
    });
}

// ---- the value of a row ----------------------------------------------------

/// One tree's fit by row, gathered from its leaf values through the
/// row-to-leaf map. numNodes is mu's length: a map that outran its table reads
/// stale capacity, which no sanitizer here sees, hence the assert.
struct GatheredFit {
  const double* mu;
  const std::uint32_t* leafOf;
  std::size_t numNodes;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    assert(leafOf[i] < numNodes);
    return mu[leafOf[i]];
  }
};

/// One tree's fit by row, read from the dense slab.
struct DenseFit {
  const double* fits;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    return fits[i];
  }
};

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
};
template <typename Held, typename Fit>
ResponseLess(const double*, const Held*, Fit) -> ResponseLess<Held, Fit>;

/// A later tree's residual: the one before it, with this tree's old fit
/// admitted and the previous tree's new fit retired.
template <typename Held, typename Fit>
struct ResidualRolled {
  const Held* resid;
  Fit fit;
  Fit previousFit;

  BARTCORE_ALWAYS_INLINE double operator()(std::size_t i) const {
    return static_cast<double>(resid[i]) + (fit(i) - previousFit(i));
  }
};
template <typename Held, typename Fit>
ResidualRolled(const Held*, Fit, Fit) -> ResidualRolled<Held, Fit>;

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

/// Writes the value of a row without a positive weight and leaves the others.
struct StoreRowOut {
  double* out;
  const double* weights;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t,
                                         double value) const {
    out[i] = weights[i] > 0.0 ? out[i] : value;
  }
};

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

/// The largest absolute value among those a pass hands it, 0 where it hands
/// none. A NaN is passed over. It is kept by lane, so that no row waits on the
/// row before it.
class LargestMagnitude {
public:
  static constexpr std::size_t count = 4;

  BARTCORE_ALWAYS_INLINE void add(std::size_t, std::size_t lane, double value) {
    const double magnitude = std::fabs(value);
    lanes_[lane] = magnitude > lanes_[lane] ? magnitude : lanes_[lane];
  }

  double value() const {
    return *std::max_element(lanes_.begin(), lanes_.end());
  }

private:
  std::array<double, count> lanes_{};
};

/// The largest absolute values of the rows of positive weight and of the
/// others, apart.
struct LargestByWeight {
  const double* weights;
  LargestMagnitude in, out;

  BARTCORE_ALWAYS_INLINE void add(std::size_t i, std::size_t lane,
                                  double value) {
    const bool isIn = weights[i] > 0.0;
    in.add(i, lane, isIn ? value : 0.0);
    out.add(i, lane, isIn ? 0.0 : value);
  }
};

/// Folds a row's value into the largest seen, a LargestMagnitude or a
/// LargestByWeight.
template <typename Largest>
struct FoldMagnitude {
  static constexpr std::size_t batch = LargestMagnitude::count;

  Largest& largest;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t lane,
                                         double value) const {
    largest.add(i, lane, value);
  }
};
template <typename Largest>
FoldMagnitude(Largest&) -> FoldMagnitude<Largest>;

/// Folds what an array holds for the row into the largest seen, whatever the
/// row's value.
template <typename Largest>
struct FoldMagnitudeOf {
  static constexpr std::size_t batch = LargestMagnitude::count;

  const double* rows;
  Largest& largest;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t lane,
                                         double) const {
    largest.add(i, lane, rows[i]);
  }
};
template <typename Largest>
FoldMagnitudeOf(const double*, Largest&) -> FoldMagnitudeOf<Largest>;

/// Folds the fits of trees 0 to \p numTrees - 1 into \p held, a value a row for
/// \p numRows rows, in tree order: ((held op fit) op fit) op ..., Op being the
/// operation. fitOf(t) is tree t's fit by row, of one type for every tree. What
/// is formed goes to \p consume, whose first is to store it in \p held.
///
/// Four trees are taken a pass over the rows, which keeps that order exactly
/// and reads and writes what is held a quarter as often.
template <typename Op, typename FitOf, typename... Consume>
void foldFits(std::size_t numTrees, std::size_t numRows, const FitOf& fitOf,
              const double* held, const Consume&... consume) {
  using Fit = decltype(fitOf(std::size_t(0)));
  std::size_t t = 0;
  for ( ; t + 4 <= numTrees; t += 4)
    forEachRow<double>(
      numRows,
      Folded<Op, Fit, 4>{held,
                         {fitOf(t), fitOf(t + 1), fitOf(t + 2), fitOf(t + 3)}},
      consume...);
  for ( ; t < numTrees; ++t)
    forEachRow<double>(numRows, Folded<Op, Fit, 1>{held, {fitOf(t)}},
                       consume...);
}

/// Brings an array of row numbers into cache in step with the pass, one hint a
/// cache line. The batches tile the rows, so the first batch to start in a line
/// starts within its first width rows and no later one does: hinting there
/// gives each line one hint at any width up to a line. Does nothing where the
/// hints do not pay (BARTCORE_WARMS_ROWS).
struct WarmRows {
  static constexpr std::size_t rowsPerLine = 64 / sizeof(index_t);

  const index_t* rows;

  template <std::size_t index, std::size_t width, typename Stored>
  BARTCORE_ALWAYS_INLINE void operator()([[maybe_unused]] std::size_t i,
                                         Lane<index, width>, Stored) const {
    static_assert(width <= rowsPerLine, "a batch spans more than a line");
    if constexpr (BARTCORE_WARMS_ROWS && index == 0)
      if (i % rowsPerLine < width) BARTCORE_PREFETCH(rows + i);
  }
};

/// What is summed over a node's rows: z, the rows unweighted, or w and w z.
enum class LeafSum { response, weightAndResponse };

/// The rows' weights as a kind of sum takes them: none for LeafSum::response,
/// whose sum of w is the row count.
template <LeafSum kind>
struct RowWeights {};

template <>
struct RowWeights<LeafSum::weightAndResponse> {
  const double* values;

  BARTCORE_ALWAYS_INLINE double operator[](std::size_t i) const {
    return values[i];
  }
};

/// Calls body with the RowWeights weights names, unweighted where it is null:
/// the one place a null pointer stands for unit weights.
template <typename Body>
BARTCORE_ALWAYS_INLINE inline decltype(auto)
withRowWeights(const double* weights, Body&& body) {
  if (weights == nullptr) return body(RowWeights<LeafSum::response>{});
  return body(RowWeights<LeafSum::weightAndResponse>{weights});
}

template <LeafSum kind>
class LeafRuns;

/// The sums of each node of a tree that a kind takes, each kept in four banks
/// by the lane a row falls in: with a single accumulator every add would wait
/// for the last.
///
/// The banks fix the order of summation and so are part of the draws. Row i of
/// n falls in bank 0 among the first n % 4 rows and in bank (i - n % 4) % 4
/// after them, whatever the build and the thread count.
///
/// A node's sums share one slot a bank, so a row finds its slot once for both:
/// held apart, the compiler cannot tell that two banks have the same layout.
template <LeafSum kind>
class LeafBanks {
public:
  static constexpr std::size_t count = 4;

  /// Zeroes the sums of a tree of numNodes nodes.
  void reset(std::size_t numNodes) {
    numNodes_ = numNodes;
    slots_.assign(count * numNodes, Slot{});
  }

  BARTCORE_ALWAYS_INLINE void add(std::size_t bank, std::size_t node,
                                  double response)
    requires(kind == LeafSum::response)
  {
    slots_[bank * numNodes_ + node].response += response;
  }

  BARTCORE_ALWAYS_INLINE void add(std::size_t bank, std::size_t node,
                                  double weightedResponse, double weight)
    requires(kind == LeafSum::weightAndResponse)
  {
    Slot& slot = slots_[bank * numNodes_ + node];
    slot.response += weightedResponse;
    slot.weight += weight;
  }

  /// A node's sum of z, or of w z, ((b0 + b1) + b2) + b3: any other grouping
  /// is another draw.
  double response(std::size_t node) const {
    return total(node, &Slot::response);
  }

  /// A node's sum of w, in the same order.
  double weight(std::size_t node) const
    requires(kind == LeafSum::weightAndResponse)
  {
    return total(node, &Slot::weight);
  }

private:
  struct ResponseSlot {
    double response = 0.0;
  };
  struct WeightedSlot {
    double response = 0.0;
    double weight = 0.0;
  };
  using Slot = std::conditional_t<kind == LeafSum::response, ResponseSlot,
                                  WeightedSlot>;

  double total(std::size_t node, double Slot::* sum) const {
    double result = slots_[node].*sum;
    for (std::size_t bank = 1; bank < count; ++bank)
      result += slots_[bank * numNodes_ + node].*sum;
    return result;
  }

  std::vector<Slot> slots_;
  std::size_t numNodes_ = 0;

  friend class LeafRuns<kind>;
};

/// A pass's sums gathered into LeafBanks with each lane's run of rows in one
/// node carried in a register: the lane writes the run to the node's slot as
/// it leaves the node, so no add waits on a store of its own lane. The adds
/// and their order are the banks', and so are the bits.
///
/// Made after the banks' reset; the banks hold the sums once finish() has
/// written the runs still open.
template <LeafSum kind>
class LeafRuns {
public:
  static constexpr std::size_t count = LeafBanks<kind>::count;

  explicit LeafRuns(LeafBanks<kind>& banks)
    : slots_(banks.slots_.data()), numNodes_(banks.numNodes_) {}

  BARTCORE_ALWAYS_INLINE void add(std::size_t bank, std::size_t node,
                                  double response)
    requires(kind == LeafSum::response)
  {
    // The node's slot is read before the run is written: a lane that stays
    // in its node does not wait on that store, whose value it does not use.
    Slot* const slots = slots_ + bank * numNodes_;
    const double held = slots[node].response;
    slots[node_[bank]].response = run_[bank].response;
    run_[bank].response =
      (node == node_[bank] ? run_[bank].response : held) + response;
    node_[bank] = node;
  }

  BARTCORE_ALWAYS_INLINE void add(std::size_t bank, std::size_t node,
                                  double weightedResponse, double weight)
    requires(kind == LeafSum::weightAndResponse)
  {
    Slot* const slots = slots_ + bank * numNodes_;
    const Slot held = slots[node];
    slots[node_[bank]] = run_[bank];
    const bool stays = node == node_[bank];
    run_[bank].response =
      (stays ? run_[bank].response : held.response) + weightedResponse;
    run_[bank].weight = (stays ? run_[bank].weight : held.weight) + weight;
    node_[bank] = node;
  }

  /// Writes each lane's open run to its node's slot.
  void finish() {
    for (std::size_t bank = 0; bank < count; ++bank)
      slots_[bank * numNodes_ + node_[bank]] = run_[bank];
  }

private:
  using Slot = typename LeafBanks<kind>::Slot;

  Slot* slots_;
  std::size_t numNodes_;
  // Each lane starts in node 0 with an empty run: until the lane leaves it,
  // writing the run to node 0's slot writes the zero already there.
  std::array<std::size_t, count> node_{};
  std::array<Slot, count> run_{};
};

/// Whether the combined pass gathers a kind of sum in LeafRuns rather than
/// straight into its banks: the one place a platform chooses. On arm64 an add
/// into a node's bank waits on the store of the last add into it, a batch
/// earlier, wherever rows run in one node, as most rows of a small tree do;
/// carried in a register, the unweighted sums do not wait. Weighted, the two
/// runs a lane cost more than the wait, and on x86 the wait is not what limits
/// the pass.
template <LeafSum kind>
inline constexpr bool gathersInRuns =
#if defined(__aarch64__)
  kind == LeafSum::response;
#else
  false;
#endif

/// Calls pass with where a kind of sum is gathered, LeafRuns over banks if
/// inRuns or banks itself, and leaves every row's value in banks.
template <LeafSum kind, bool inRuns = gathersInRuns<kind>, typename Pass>
BARTCORE_ALWAYS_INLINE inline void gatherInBanks(LeafBanks<kind>& banks,
                                                 const Pass& pass) {
  if constexpr (inRuns) {
    LeafRuns<kind> runs(banks);
    pass(runs);
    runs.finish();
  } else {
    pass(banks);
  }
}

/// Adds a row's value to the sums of the node it falls in, in the bank of its
/// lane: Sums is LeafBanks or LeafRuns.
template <LeafSum kind, typename Sums = LeafBanks<kind>>
struct AddToLeaf {
  static constexpr std::size_t batch = Sums::count;

  const std::uint32_t* leafOf;
  [[no_unique_address]] RowWeights<kind> weights;
  Sums& sums;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t lane,
                                         double value) const {
    const std::size_t node = leafOf[i];
    if constexpr (kind == LeafSum::response) {
      sums.add(lane, node, value);
    } else {
      // read once: the compiler has to allow that the sums overwrite it
      const double w = weights[i];
      sums.add(lane, node, w * value, w);
    }
  }
};

// ---- the sums of one leaf --------------------------------------------------

/// What the rows of one leaf come to: sum w and sum w z.
struct RowSums {
  double weight = 0.0;
  double response = 0.0;
};

namespace detail {

/// sumRows() over rows rowAt(0) to rowAt(n - 1).
template <typename Held, typename RowAt, LeafSum kind>
BARTCORE_ALWAYS_INLINE inline RowSums sumRowsAt(const Held* z, RowAt rowAt,
                                                std::size_t n,
                                                [[maybe_unused]]
                                                RowWeights<kind> weights) {
  // rows whose terms are added to one another before they join the sum
  constexpr std::size_t numTerms = 5;
  const auto response = [&](std::size_t m) BARTCORE_ALWAYS_INLINE {
    return static_cast<double>(z[rowAt(m)]);
  };
  RowSums sums;
  if constexpr (kind == LeafSum::response) {
    sums.weight = static_cast<double>(n);
    forEachBatch<numTerms>(
      n, [&]<std::size_t... lane>(std::size_t m, std::index_sequence<lane...>)
           BARTCORE_ALWAYS_INLINE {
        sums.response += (... + response(m + lane));
      });
  } else {
    const auto weight = [&](std::size_t m) BARTCORE_ALWAYS_INLINE {
      return weights[rowAt(m)];
    };
    const auto product = [&](std::size_t m) BARTCORE_ALWAYS_INLINE {
      return weight(m) * response(m);
    };
    forEachBatch<numTerms>(
      n, [&]<std::size_t... lane>(std::size_t m, std::index_sequence<lane...>)
           BARTCORE_ALWAYS_INLINE {
        sums.weight += (... + weight(m + lane));
        // The compiler may fuse a product with an add of the same expression
        // where the target can, so which of the two a row takes is part of the
        // draws; clang's vectorizer, taking the loop, forms the products apart.
        // Each copy of this code decides for itself.
        if constexpr (sizeof...(lane) == 1)
          sums.response += weight(m) * response(m);
        else
          sums.response += (... + product(m + lane));
      });
  }
  return sums;
}

}  // namespace detail

/// sum w and sum w z over n rows: rows[0] to rows[n - 1], or 0 to n - 1 where
/// rows is null. Every term is double, whatever z is held in.
///
/// The n % 5 first rows join the sums one by one and the rest in fives, each
/// five summed first. That order is part of the draws.
template <typename Held, LeafSum kind>
RowSums sumRows(const Held* z, const index_t* rows, std::size_t n,
                RowWeights<kind> weights) {
  if (rows == nullptr)
    return detail::sumRowsAt(
      z, [](std::size_t m) BARTCORE_ALWAYS_INLINE { return m; }, n, weights);
  return detail::sumRowsAt(
    z,
    [rows](std::size_t m) BARTCORE_ALWAYS_INLINE {
      return static_cast<std::size_t>(rows[m]);
    },
    n, weights);
}

}  // namespace bartcore

#endif  // BARTCORE_ROWPASS_HPP
