#ifndef BARTCORE_ROWPASS_HPP
#define BARTCORE_ROWPASS_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>

#include "data.hpp"

/// \file
/// A pass over the rows, put together from a value and what is done with it.
///
/// forEachRow() forms a row's value and hands it to each consumer in turn:
///
///     forEachRow<float>(n, ResidualRolled{resid, fit, previousFit},
///                       StoreRow{resid}, AddToLeaf<LeafSum::response>{...});
///
/// A value is called with a row and a consumer with a row, its lane and the
/// value. Neither knows of batches: forEachBatch() is the only loop and the
/// only unroll. sumRows() is the same loop over the rows of one leaf.

namespace bartcore {

/// Prefetch hint, guarded the way misc/intrinsic.h guards its builtins: gcc
/// and clang take the builtin, anything else gets nothing. Expanding to
/// nothing is correct, not a fallback - a hint moves no value, so its absence
/// costs locality and changes no result.
///
/// BARTCORE_ALWAYS_INLINE, before a function or after a lambda's parameters,
/// inlines it whatever the compiler's size estimate says. The passes are some
/// tens of small calls deep and run once a row: one call left standing puts
/// the batch on the stack and up to doubles the pass's time.
#if defined(__GNUC__) || defined(__clang__)
#  define BARTCORE_PREFETCH(_P_) __builtin_prefetch(_P_)
#  define BARTCORE_ALWAYS_INLINE __attribute__((always_inline))
#else
#  define BARTCORE_PREFETCH(_P_) ((void) 0)
#  define BARTCORE_ALWAYS_INLINE
#endif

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

/// Forms value(i) for every row i of [0, n), converts it to Stored, and calls
/// consume(i, lane, stored) for each consumer, lane being the row's place in
/// its batch. The first consumer takes every row of a batch, then the next.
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
        (consumer(first + lane, lane, values[lane]), ...);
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

/// Brings an array of row numbers into cache in step with the pass, one hint a
/// cache line: a line holds 16 of them and a batch four rows.
struct WarmRows {
  const index_t* rows;

  template <typename Stored>
  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t lane,
                                         Stored) const {
    if (lane == 0 && i % 16 < 4) BARTCORE_PREFETCH(rows + i);
  }
};

/// What AddToLeaf sums over a node's rows: z, or w and w z.
enum class LeafSum { response, weightAndResponse };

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
};

/// Adds a row's value to the sums of the node it falls in. weights is read for
/// the weighted kind alone.
template <LeafSum kind>
struct AddToLeaf {
  static constexpr std::size_t batch = LeafBanks<kind>::count;

  const std::uint32_t* leafOf;
  const double* weights;
  LeafBanks<kind>& banks;

  BARTCORE_ALWAYS_INLINE void operator()(std::size_t i, std::size_t lane,
                                         double value) const {
    const std::size_t node = leafOf[i];
    if constexpr (kind == LeafSum::response) {
      banks.add(lane, node, value);
    } else {
      // read once: the compiler has to allow that the sums overwrite it
      const double w = weights[i];
      banks.add(lane, node, w * value, w);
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
template <typename Held, typename RowAt>
BARTCORE_ALWAYS_INLINE inline RowSums sumRowsAt(const Held* z, RowAt rowAt,
                                                std::size_t n,
                                                const double* weights) {
  // rows whose terms are added to one another before they join the sum
  constexpr std::size_t numTerms = 5;
  const auto response = [&](std::size_t m) BARTCORE_ALWAYS_INLINE {
    return static_cast<double>(z[rowAt(m)]);
  };
  RowSums sums;
  if (weights == nullptr) {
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
        // clang fuses a product with an add of the same expression where the
        // target can, so which of the two a row takes is part of the draws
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
/// rows is null. Null weights are ones. Every term is double, whatever z is
/// held in.
///
/// The n % 5 first rows join the sums one by one and the rest in fives, each
/// five summed first. That order is part of the draws.
template <typename Held>
RowSums sumRows(const Held* z, const index_t* rows, std::size_t n,
                const double* weights) {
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
