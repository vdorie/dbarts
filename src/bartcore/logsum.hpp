#ifndef BARTCORE_LOGSUM_HPP
#define BARTCORE_LOGSUM_HPP

// The log of a sum given by its logs, and a sum of logs over rows kept as a
// running product.

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace bartcore {

/// log(exp(\p a) + exp(\p b)). Where one is minus infinity, a sum of nothing,
/// the other is returned as it is.
inline double logSumExp(double a, double b) {
  if (a == -HUGE_VAL) return b;
  if (b == -HUGE_VAL) return a;
  const double larger = a > b ? a : b;
  const double smaller = a > b ? b : a;
  return larger + std::log1p(std::exp(smaller - larger));
}

/// The sums S_k = sum_i m_i log(f_ik) over rows i, for numLanes values of k at
/// once, at a log for every few hundred bits the products grow by instead of
/// one for every row and lane.
///
/// A whole count m_i below 2^16 is read in base 16: at each place where its
/// digit is not 0, f_i multiplies the running product kept for that place and
/// digit, and S_k is the sum over places p and digits d of d 16^p times the log
/// of their product. A count below 16 costs one product. A product is taken
/// out, its log added to the sum, as soon as it leaves [2^-500, 2^500]; a
/// factor in that range times such a product lies in [2^-1000, 2^1000] and is
/// normal. Every other term is added as m_i log(f_ik): one whose count is not
/// whole or is too large, or whose factor is out of range, zero, infinite and
/// NaN included.
///
/// Rounding: with u = 2^-53, a term adds at most m_i u to the error of its
/// lane by its one multiplication, and a factor formed as a rounded 1 + t
/// another m_i u. A product taken out holds 346 or more of the log in the lane
/// that left the range, perhaps next to nothing in another, and its addition
/// rounds every S_k once. A sum of the rows' own logs rounds S_k once a row.
///
/// The factors of one row run in one order over the lanes, the same order for
/// every row, so that the first and last lanes hold the extremes of a row and
/// of a product, and they alone are tested.
template <std::size_t numLanes>
class LogProductSum {
public:
  /// The lanes held: more than one is rounded up to an even number, which
  /// lets a compiler fill its vectors. A caller sets the extra factor to 1.
  static constexpr std::size_t width =
    numLanes == 1 ? 1 : numLanes + numLanes % 2;
  using Lanes = std::array<double, width>;

  /// Adds \p count times the log of each factor.
  void add(const Lanes& factors, double count) {
    const bool fits = count >= 0.0 && count < 0x1p16;
    unsigned digits = fits ? static_cast<unsigned>(count) : 0u;
    if (static_cast<double>(digits) != count || !inRange(factors)) {
      if (count != 0.0) addLogs(sum_, factors, count);
      return;
    }
    for (unsigned place = 0; digits != 0; ++place, digits /= 16u) {
      const unsigned slot = 16u * place + digits % 16u;
      if (digits % 16u != 0) multiply(factors, slot);
    }
  }

  /// The sums so far, those past numLanes 0.
  Lanes total() const {
    Lanes result(sum_);
    for (std::uint64_t left = inUse_; left != 0; left &= left - 1) {
      const unsigned slot = static_cast<unsigned>(std::countr_zero(left));
      addLogs(result, products_[slot], timesOf(slot));
    }
    return result;
  }

private:
  /// Whether every lane of \p values lies in [2^-500, 2^500], read off its
  /// two ends; false at a NaN.
  static bool inRange(const Lanes& values) {
    const double first = values[0], last = values[numLanes - 1];
    return first >= 0x1p-500 && first <= 0x1p500 && last >= 0x1p-500 &&
           last <= 0x1p500;
  }

  /// How many times a slot's product counts: its digit times 16^place.
  static double timesOf(unsigned slot) {
    return std::ldexp(static_cast<double>(slot % 16u),
                      static_cast<int>(slot / 16u * 4u));
  }

  static void addLogs(Lanes& sum, const Lanes& values, double count) {
    for (std::size_t k = 0; k < numLanes; ++k)
      sum[k] += count * std::log(values[k]);
  }

  /// Multiplies \p factors into a slot's product, which starts as the first
  /// factors it is given.
  void multiply(const Lanes& factors, unsigned slot) {
    const std::uint64_t bit = std::uint64_t{1} << slot;
    Lanes& product = products_[slot];
    if ((inUse_ & bit) == 0) {
      product = factors;
      inUse_ |= bit;
      return;
    }
    for (std::size_t k = 0; k < width; ++k) product[k] *= factors[k];
    if (!inRange(product)) {
      addLogs(sum_, product, timesOf(slot));
      inUse_ &= ~bit;
    }
  }

  Lanes sum_{};
  /// Bit s: whether products_[s] holds a product; its values are unset where
  /// it does not.
  std::uint64_t inUse_ = 0;
  std::array<Lanes, 64> products_; // slot 16 place + digit, four places
};

} // namespace bartcore

#endif // BARTCORE_LOGSUM_HPP
