// One Polya-Gamma latent per row, drawn by one rule on the row's shape b and
// log-odds psi, for every family that draws such latents (LogisticResponse,
// NBResponse, MultinomialForestCombiner). In order:
//
// 1. psi not finite: NaN, no generator draw, as the unit draw itself gives;
// 2. fl(b |psi|) >= 2^222: the mean draw;
// 3. b from 1,000 to 1e6 at a row that is not marked, where |psi| is below
//    kRejectionAbsPsi or case 4 would take more than stepPieces(b) draws: the
//    accept-or-keep step from the row's value;
// 4. |psi| from kRejectionAbsPsi on and b > 1: the sum of exact rejection
//    draws, one for each piece of the shape;
// 5. otherwise the split: floor(b) unit draws, plus an exact rejection draw of
//    the fraction where b is not whole.
//
// Cases 3 to 5 share the rows by round edges near where their times met. The
// rule reads b, psi and the mark, never the row's value, so each row's update
// keeps its conditional distribution.

#ifndef BARTCORE_PGROWS_HPP
#define BARTCORE_PGROWS_HPP

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <type_traits>
#include <vector>

#include <external/random.h>

#include "pgdraw.hpp"
#include "pgstep.hpp"

namespace bartcore {

/// How a chain's Polya-Gamma rows were drawn, counted from the chain's start.
struct LatentStepCounts {
  std::uint64_t steps = 0;      ///< by the accept-or-keep step
  std::uint64_t rejections = 0; ///< by rejection draws of the pieces
  /// by the split, with a fraction's rejection draw
  std::uint64_t rejectionSplits = 0;
  std::uint64_t closeCalls = 0; ///< draws of any kind rounding left undecided

  LatentStepCounts& operator+=(const LatentStepCounts& other) {
    steps += other.steps;
    rejections += other.rejections;
    rejectionSplits += other.rejectionSplits;
    closeCalls += other.closeCalls;
    return *this;
  }
};

// 1e5 rows over 43,000 sweeps pass 2^32 draws, and long is 32 bits on Windows
static_assert(
  sizeof(LatentStepCounts::steps) == 8 &&
    sizeof(LatentStepCounts::rejections) == 8 &&
    sizeof(LatentStepCounts::rejectionSplits) == 8 &&
    sizeof(LatentStepCounts::closeCalls) == 8 &&
    std::is_unsigned_v<decltype(LatentStepCounts::steps)> &&
    std::is_unsigned_v<decltype(LatentStepCounts::rejections)> &&
    std::is_unsigned_v<decltype(LatentStepCounts::rejectionSplits)> &&
    std::is_unsigned_v<decltype(LatentStepCounts::closeCalls)>,
  "the latent draw counts must be unsigned 64-bit"
);

/// What a row's draw did: drew a new value, kept the old one on a close
/// call, or stopped before it settled because the run asked to.
enum class RowDraw { drawn, closeCall, stopped };

/// Which draw the rows with a finite psi take: the rule; or forced, outside
/// the mean draw's region, to the step at every unmarked row (a marked row
/// takes the rule without the step) or to the rejection draws of the shape's
/// pieces; or forced to the split at every row, which draws each whole row
/// exactly as the unit sum always has.
enum class LatentMethod { rule, step, rejection, split };

/// Settings only tests use, so they can reach what fits make too rare to
/// see; the defaults are every fit's.
struct LatentTestSettings {
  /// Widens every enclosure a rejection try or a step decides on by this on
  /// each side, so draws end in close calls.
  double widen = 0.0;
  /// Scales the shape the rule reads its step region at, so that both the
  /// least shape that steps and the pieces a row takes in the step's place are
  /// met at a fixture's shapes.
  double regionScale = 1.0;
  /// The chance, in [0, 1], that a step keeps the row's value without
  /// proposing. The lazy step keeps every distribution the step keeps, and a
  /// row stepped from a value that is not a draw of its conditional stays
  /// there, where a joint check sees it, rather than being replaced by a
  /// proposal that is nearly always accepted.
  double stepKeep = 0.0;
};

/// The per-chain state of the rule: the counts, the step's workspace and one
/// log-density cache per row, both allocated at the chain's first step, the
/// method and the test-only settings.
/// The chain's generator must be the Mersenne Twister, whose uniforms carry
/// whole 32-bit words.
class PolyaGammaRows {
public:
  /// Draws row \p row's latent PG(\p b, \p psi), b >= 0, into \p omega, which
  /// holds the row's installed value on entry; \p marked is the row's mark.
  /// At b = 0 the draw is the empty sum, 0, at any \p psi, no number drawn.
  /// \p poll charges the draws to the run's cancel: charge(n) counts n unit
  /// draws' worth of work and is true when the run asked to stop, after which
  /// this returns stopped with \p omega as it was and nothing counted; the
  /// split is charged after every unit and once for its fraction's tries, the
  /// rejection draws after every piece, every other draw once, when it is done.
  /// A close call keeps \p omega.
  template <class Poll>
  [[gnu::always_inline]] RowDraw draw(
    std::size_t row,
    double b,
    double psi,
    bool marked,
    ext_rng* rng,
    Poll& poll,
    double& omega
  ) {
    if (!isUnitSum(b, psi))
      return drawByCase(row, b, psi, marked, rng, poll, omega);
    double sum;
    if (!pgdensity::drawUnits(
          static_cast<std::uint64_t>(static_cast<std::int64_t>(b)),
          psi,
          rng,
          poll,
          sum
        ))
      return RowDraw::stopped;
    omega = sum;
    return RowDraw::drawn;
  }

  /// Draws row \p row's PG(\p b, \p psi), b >= 0, into \p omega for a caller
  /// with no earlier value a step or a close call may keep, one that holds none
  /// or whose last was drawn for another conditional: as draw() draws a marked
  /// row, and again after a close call, each one counted. False where \p poll
  /// stops it, \p omega then no draw.
  template <class Poll>
  bool drawFresh(
    std::size_t row,
    double b,
    double psi,
    ext_rng* rng,
    Poll& poll,
    double& omega
  ) {
    RowDraw drawn;
    do {
      omega = 0.25 * b;
      drawn = draw(row, b, psi, true, rng, poll, omega);
    } while (drawn == RowDraw::closeCall);
    return drawn == RowDraw::drawn;
  }

  /// How the rows were drawn since this object was made.
  const LatentStepCounts& counts() const { return counts_; }

  /// Whether a row of shape \p b takes the step at some log-odds, its draw
  /// then reading its mark.
  bool canStep(double b) const {
    return method_ == LatentMethod::step ||
           (method_ == LatentMethod::rule &&
            test_.regionScale * b >= pgdensity::kStepShapeFloor);
  }

  /// The method the rows are drawn by: the rule unless a test forces one.
  LatentMethod method() const { return method_; }
  /// Forces \p method on every later draw, or restores the rule.
  void setMethod(LatentMethod method) {
    method_ = method;
    boundUnitSum();
  }

  /// Replaces the test-only settings; the defaults are every fit's.
  void setTestSettings(const LatentTestSettings& settings) {
    test_ = settings;
    boundUnitSum();
  }

private:
  /// The step's charge to the poll, in unit draws: about what one costs at
  /// the shapes where the rule starts to take it.
  static constexpr long kStepPollCharge = 1024;

  struct StepState {
    pgdensity::Proposal proposal;
    pgdensity::StepWorkspace workspace;
  };

  /// Whether a row's draw is the unit sum whatever its mark: under the rule, at
  /// a whole shape the step takes at no log-odds and a log-odds below the
  /// rejection draws' edge, or below the mean draw's at a shape of 1, which
  /// takes no rejection draw; and at b = 0, the empty sum, under any method and
  /// at any log-odds. Every row of a 0/1 fit passes, so draw() settles it ahead
  /// of select(), whose answer there would be the split. The cast stands in for
  /// a floor, which baseline x86-64 has no instruction for.
  bool isUnitSum(double b, double psi) const {
    namespace pg = pgdensity;
    const double edge = b == 1.0 ? pg::kMeanDrawEdge : pg::kRejectionAbsPsi;
    return b == 0.0 || (std::fabs(psi) < edge && b < unitSumShape_ &&
                        b == static_cast<double>(static_cast<std::int64_t>(b)));
  }
  /// Restates unitSumShape_ under the method and the region scale.
  void boundUnitSum() {
    unitSumShape_ = method_ == LatentMethod::rule
                      ? pgdensity::kStepShapeFloor / test_.regionScale
                      : 0.0;
  }

  /// draw() at a row isUnitSum() turns away, kept out of line: draw() is
  /// inlined in each family's row loop, where a call costs a few percent of a
  /// unit.
  template <class Poll>
  [[gnu::noinline]] RowDraw drawByCase(
    std::size_t row,
    double b,
    double psi,
    bool marked,
    ext_rng* rng,
    Poll& poll,
    double& omega
  ) {
    namespace pg = pgdensity;
    const double absPsi = std::fabs(psi);
    pg::ExtRngWordSource words{rng};
    switch (select(b, psi, marked)) {
    case pg::LatentDraw::nonFinite:
      if (poll.charge(1))
        return RowDraw::stopped;
      omega = std::numeric_limits<double>::quiet_NaN();
      return RowDraw::drawn;
    case pg::LatentDraw::mean:
      if (poll.charge(1))
        return RowDraw::stopped;
      omega = pg::meanDraw(b, absPsi);
      return RowDraw::drawn;
    case pg::LatentDraw::rejection: {
      pg::FreshDraw d;
      if (!pg::drawPieces(b, absPsi, omega, rng, words, poll, test_.widen, d))
        return RowDraw::stopped;
      ++counts_.rejections;
      return settle(d.omega, d.closeCall, omega);
    }
    case pg::LatentDraw::step: {
      if (
        test_.stepKeep > 0.0 &&
        ext_rng_simulateContinuousUniform(rng) < test_.stepKeep
      ) {
        if (poll.charge(1))
          return RowDraw::stopped;
        ++counts_.steps;
        return RowDraw::drawn;
      }
      prepareStep(row);
      step_->proposal.build(b, psi);
      const pg::StepResult r = pg::stepRow(
        step_->proposal,
        omega,
        rng,
        words,
        step_->workspace,
        caches_[row],
        test_.widen
      );
      if (poll.charge(kStepPollCharge))
        return RowDraw::stopped;
      ++counts_.steps;
      return settle(r.omega, r.closeCall, omega);
    }
    case pg::LatentDraw::split: {
      pg::FreshDraw d;
      if (!pg::drawSplit(b, psi, omega, rng, words, poll, test_.widen, d))
        return RowDraw::stopped;
      // a fraction, and only a fraction, takes rejection tries
      if (d.tries > 0)
        ++counts_.rejectionSplits;
      return settle(d.omega, d.closeCall, omega);
    }
    }
    return RowDraw::stopped;
  }

  /// The case a row takes under the method.
  pgdensity::LatentDraw select(double b, double psi, bool marked) const {
    namespace pg = pgdensity;
    const double absPsi = std::fabs(psi);
    switch (method_) {
    case LatentMethod::rule:
      break;
    case LatentMethod::step:
      if (std::isfinite(psi) && !marked && !pg::inMeanRegion(b, absPsi))
        return pg::LatentDraw::step;
      break;
    case LatentMethod::rejection:
      if (
        std::isfinite(psi) && b < pg::kWholeShapeEdge &&
        !pg::inMeanRegion(b, absPsi)
      )
        return pg::LatentDraw::rejection;
      break;
    case LatentMethod::split:
      return std::isfinite(psi) ? pg::LatentDraw::split
                                : pg::LatentDraw::nonFinite;
    }
    return pg::selectLatentDraw(
      b,
      psi,
      marked,
      [scale = test_.regionScale](double shape, double size) {
        return pg::stepCostsLess(scale * shape, size);
      }
    );
  }

  void prepareStep(std::size_t row) {
    if (!step_)
      step_ = std::make_unique<StepState>();
    if (caches_.size() <= row)
      caches_.resize(row + 1);
  }

  /// Takes a draw's value into \p omega, counting a close call; on one every
  /// draw returns the row's value, so it is kept.
  RowDraw settle(double drawn, bool closeCall, double& omega) {
    omega = drawn;
    if (!closeCall)
      return RowDraw::drawn;
    ++counts_.closeCalls;
    return RowDraw::closeCall;
  }

  LatentStepCounts counts_;
  LatentMethod method_ = LatentMethod::rule;
  LatentTestSettings test_;
  // isUnitSum() takes shapes below this, at 0 the shape 0 alone
  double unitSumShape_ = pgdensity::kStepShapeFloor;
  std::unique_ptr<StepState> step_;
  // one row's log f at its point, read only at the same point and b, so an
  // entry stays valid whichever row it was written for
  std::vector<pgdensity::TargetCache> caches_;
};

} // namespace bartcore

#endif // BARTCORE_PGROWS_HPP
