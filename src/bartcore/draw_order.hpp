#ifndef BARTCORE_DRAW_ORDER_HPP
#define BARTCORE_DRAW_ORDER_HPP

#include <algorithm>
#include <cstddef>

/// \file
/// Draws written so that each value's lie side by side, a few at a time: what
/// makes a draw holds its values side by side instead, and turning an array of
/// every draw would hold them all twice.

namespace bartcore {

/// How the draws of a prediction lie in the caller's array: a draw's values
/// side by side, the chains one after another, or a value's draws, in either
/// order of DrawOrder.
enum class DrawLayout { byDraw, byValue, byValueMerged };

/// Where a column, one value's draws over every chain, holds each draw.
struct DrawOrder {
  std::size_t numSamples = 0;
  std::size_t numChains = 1;
  /// Whether a column holds one chain's draws after another's, rather than
  /// every chain's first draw, then every chain's second.
  bool mergesChains = true;

  std::size_t columnLength() const { return numSamples * numChains; }
  std::size_t position(std::size_t chain, std::size_t sample) const {
    return mergesChains ? chain * numSamples + sample
                        : sample * numChains + chain;
  }
  /// The distance between two successive draws of one chain.
  std::size_t stride() const { return mergesChains ? 1 : numChains; }
  /// The draws each of \p numWriters keeps before it writes them out: enough
  /// that a write fills whole cache lines, and between them at most an eighth
  /// of the draws (or one each), so what is held twice stays small beside the
  /// array.
  std::size_t blockLength(std::size_t numWriters) const {
    constexpr std::size_t longest = 16;
    const std::size_t share = 8 * numWriters;
    return std::clamp((columnLength() + share - 1) / share, std::size_t(1),
                      longest);
  }
};

/// Writes \p numDraws successive draws of \p chain, the first being its draw
/// \p first, to their places in \p values, a column for each of a draw's
/// \p extent values. \p block holds them draw after draw. Writes no other
/// draw's place, so concurrent writers of different draws need no lock.
template <typename Value>
void writeDraws(const DrawOrder& order, std::size_t chain, std::size_t first,
                std::size_t numDraws, std::size_t extent, const Value* block,
                Value* values) noexcept {
  const std::size_t columnLength = order.columnLength();
  const std::size_t stride = order.stride();
  Value* column = values + order.position(chain, first);
  for (std::size_t i = 0; i < extent; ++i, column += columnLength)
    for (std::size_t s = 0; s < numDraws; ++s)
      column[s * stride] = block[s * extent + i];
}

} // namespace bartcore

#endif // BARTCORE_DRAW_ORDER_HPP
