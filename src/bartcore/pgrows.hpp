// One Polya-Gamma latent per row, drawn by one rule on the row's shape b and
// log-odds psi, for every family that draws such latents (LogisticResponse,
// NBResponse, MultinomialForestCombiner). In order:
//
// 1. b or psi not finite: NaN, no generator draw, as the unit draw itself
//    gives;
// 2. fl(b |psi|) >= 2^222: the mean draw;
// 3. |psi| from kRejectionAbsPsi on and b > 1: the sum of exact rejection
//    draws, one for each piece of the shape;
// 4. otherwise the split: floor(b) unit draws, plus an exact rejection draw of
//    the fraction where b is not whole.
//
// Cases 3 and 4 share the rows by round edges near where their times met. No
// draw reads the row's last value.

#ifndef BARTCORE_PGROWS_HPP
#define BARTCORE_PGROWS_HPP

#include <cmath>
#include <cstdint>
#include <limits>

#include <external/random.h>

#include "pgdraw.hpp"

namespace bartcore {

/// Which draw the rows with a finite psi take: the rule; or, outside the mean
/// draw's region, the rejection draws of the shape's pieces; or the split at
/// every row, which draws each whole row exactly as the unit sum always has.
enum class LatentMethod { rule, rejection, split };

/// Settings only tests use, so they can reach what fits make too rare to
/// see; the defaults are every fit's.
struct LatentTestSettings {
  /// Widens every enclosure a rejection try decides on by this on each side, so
  /// draws end in close calls, and are made again. One that leaves no try
  /// decided leaves a draw without an end.
  double widen = 0.0;
};

/// The per-chain state of the rule: the count of close calls, the method and
/// the test-only settings.
/// The chain's generator must be the Mersenne Twister, whose uniforms carry
/// whole 32-bit words.
class PolyaGammaRows {
public:
  /// Draws a latent PG(\p b, \p psi), b >= 0, into \p omega. At b = 0 the draw
  /// is the empty sum, 0, at any \p psi, no number drawn. A draw that ends in a
  /// close call is counted and made again.
  /// \p poll charges the draws to the run's cancel: charge(n) counts n unit
  /// draws' worth of work and is true when the run asked to stop, after which
  /// this returns false, \p omega then no draw. The split is charged after
  /// every unit and once for its fraction's tries, the rejection draws after
  /// every piece, every other draw once, when it is done.
  template <class Poll>
  [[gnu::always_inline]] bool
  draw(double b, double psi, ext_rng* rng, Poll& poll, double& omega) {
    if (!isUnitSum(b, psi))
      return drawByCase(b, psi, rng, poll, omega);
    return pgdensity::drawUnits(
      static_cast<std::uint64_t>(static_cast<std::int64_t>(b)),
      psi,
      rng,
      poll,
      omega
    );
  }

  /// The draws rounding left undecided since this object was made. 64 bits: 1e5
  /// rows over 43,000 sweeps pass 2^32 draws, and long is 32 bits on Windows.
  std::uint64_t closeCalls() const { return closeCalls_; }

  /// Forces \p method on every later draw, or restores the rule.
  void setMethod(LatentMethod method) {
    method_ = method;
    unitSumShape_ =
      method == LatentMethod::rule ? pgdensity::kWholeShapeEdge : 0.0;
  }

  /// Replaces the test-only settings; the defaults are every fit's.
  void setTestSettings(const LatentTestSettings& settings) { test_ = settings; }

private:
  /// Whether a row's draw is the unit sum: under the rule, at a whole shape and
  /// a log-odds below the rejection draws' edge, or below the mean draw's at a
  /// shape of 1, which takes no rejection draw; and at b = 0, the empty sum,
  /// under any method and at any log-odds. Every row of a 0/1 fit passes, so
  /// draw() settles it ahead of select(), whose answer there would be the split.
  /// The cast stands in for a floor, which baseline x86-64 has no instruction
  /// for.
  bool isUnitSum(double b, double psi) const {
    namespace pg = pgdensity;
    const double edge = b == 1.0 ? pg::kMeanDrawEdge : pg::kRejectionAbsPsi;
    return b == 0.0 || (std::fabs(psi) < edge && b < unitSumShape_ &&
                        b == static_cast<double>(static_cast<std::int64_t>(b)));
  }

  /// draw() at a row isUnitSum() turns away, kept out of line: draw() is
  /// inlined in each family's row loop, where a call costs a few percent of a
  /// unit.
  template <class Poll>
  [[gnu::noinline]] bool
  drawByCase(double b, double psi, ext_rng* rng, Poll& poll, double& omega) {
    namespace pg = pgdensity;
    const double absPsi = std::fabs(psi);
    pg::ExtRngWordSource words{rng};
    const pg::LatentDraw how = select(b, psi);
    for (;;) {
      pg::FreshDraw drawn;
      switch (how) {
      case pg::LatentDraw::nonFinite:
        if (poll.charge(1))
          return false;
        drawn.omega = std::numeric_limits<double>::quiet_NaN();
        break;
      case pg::LatentDraw::mean:
        if (poll.charge(1))
          return false;
        drawn.omega = pg::meanDraw(b, absPsi);
        break;
      case pg::LatentDraw::rejection:
        if (!pg::drawPieces(b, absPsi, rng, words, poll, test_.widen, drawn))
          return false;
        break;
      case pg::LatentDraw::split:
        if (!pg::drawSplit(b, psi, rng, words, poll, test_.widen, drawn))
          return false;
        break;
      }
      if (!drawn.closeCall) {
        omega = drawn.omega;
        return true;
      }
      ++closeCalls_;
    }
  }

  /// The case a row takes under the method.
  pgdensity::LatentDraw select(double b, double psi) const {
    namespace pg = pgdensity;
    switch (method_) {
    case LatentMethod::rule:
      break;
    case LatentMethod::rejection:
      if (
        std::isfinite(b) && std::isfinite(psi) &&
        !pg::inMeanRegion(b, std::fabs(psi))
      )
        return pg::LatentDraw::rejection;
      break;
    case LatentMethod::split:
      return std::isfinite(psi) ? pg::LatentDraw::split
                                : pg::LatentDraw::nonFinite;
    }
    return pg::selectLatentDraw(b, psi);
  }

  std::uint64_t closeCalls_ = 0;
  LatentMethod method_ = LatentMethod::rule;
  LatentTestSettings test_;
  // isUnitSum() takes shapes below this, at 0 the shape 0 alone
  double unitSumShape_ = pgdensity::kWholeShapeEdge;
};

} // namespace bartcore

#endif // BARTCORE_PGROWS_HPP
