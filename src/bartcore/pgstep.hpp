#ifndef BARTCORE_PGSTEP_HPP
#define BARTCORE_PGSTEP_HPP

// One independence Metropolis-Hastings step for PG(b, psi) on one row, from
// the proposal q of pgdensity.hpp. The step accepts a draw y from the
// current point x when U < r, r = f(y) q(x) / (f(x) q(y)), and decides it on
// interval endpoints: log r = W(y) - W(x), W = log f - log q, is enclosed
// from the evaluator's enclosures of log f and log q, intersected over its
// levels, and from the closed-form bounds of pgbounds.hpp, and the step
// accepts when log r's lower end reaches the uniform's upper threshold and
// keeps x when its upper end is at most the lower one. Every source is a
// valid enclosure, so a decision is the exact step's whatever the sources;
// a step no source decides keeps x as a counted close call.

#include <cmath>
#include <limits>

#include <external/random.h>

#include "pgbounds.hpp"
#include "pgdensity.hpp"
#include "pgdraw.hpp"

namespace bartcore {
namespace pgdensity {

/// The value of b K^2, for shape b and a proposal of K terms, from which the
/// step tries the evaluator's level 2 first. Level 0's work grows with both
/// while a decided level 2 costs about 3 to 15 ms throughout; timed at the
/// mean on shapes 1e5 to 1e7 and K 6 to 113, the order this picks is the
/// faster one or within 1.3 times of it.
inline constexpr double kLevelTwoFirstWork = 4e8;

/// The order in which the step tries the evaluator's levels at shape \p b
/// for a proposal of \p K terms: 2, 0, 1 from b K^2 = kLevelTwoFirstWork,
/// 0, 1, 2 below it. The order changes the work, never a decision.
struct LevelOrder {
  int level[kNumLevels];
};
inline LevelOrder levelOrder(double b, int K) {
  if (b * static_cast<double>(K) * K >= kLevelTwoFirstWork)
    return LevelOrder{{2, 0, 1}};
  return LevelOrder{{0, 1, 2}};
}

/// The least shape that steps, a round number read off the timed cost of each
/// draw. The step's cost is about level in shapes up to 10,000 and the unit
/// sum's proportional to them: the two meet at shapes of about 1,000 to 1,100
/// at psi 0.
inline constexpr double kStepShapeFloor = 1000.0;
/// The largest shape that steps, the largest at which the densities' error
/// bounds are pinned against reference values.
inline constexpr double kStepLargestShape = 1e6;

/// The most rejection draws a row of shape \p b takes in the step's place,
/// round numbers read off the two times. They meet at about 500 draws at shapes
/// of a few thousand, where the step's cost is level, and at more as it grows
/// with the shape.
inline double stepPieces(double b) { return 400.0 + b / 20.0; }

/// Whether the step costs less than the fresh draws at shape \p b and log-odds
/// of size \p absPsi: the unit sum below kRejectionAbsPsi, and from it on the
/// rejection draws of the shape's pieces. A row whose log-odds cross an edge
/// changes draw from one sweep to the next, which keeps its distribution: the
/// choice is settled by b and psi, both given when the latent is drawn, and
/// each draw keeps PG(b, psi).
inline bool stepCostsLess(double b, double absPsi) {
  return b >= kStepShapeFloor && b <= kStepLargestShape &&
         (absPsi < kRejectionAbsPsi ||
          b > stepPieces(b) * rejectionPiece(absPsi));
}

/// The step floor, a bound on the chance of a close call: the width of
/// log r's enclosure as the step forms it from four evaluator enclosures
/// with no other source (twice the radii, each density's largest taken
/// twice, and the outward rounding of the enclosures' ends, of W and of
/// log r, at most 18 u of the magnitudes summed, each density's largest
/// |log| and radius taken twice), each threshold's slack (the library's log
/// error, the widening and its rounding, (2 u_L + 2 u) |log U| + 2^-1000 to
/// first order; U |log U| <= 1/e, so under 2 u_L of U's measure for both),
/// and the uniform's grain.
inline double
stepFloor(double radF, double radQ, double midF, double midQ, int beta = 53) {
  const double radii = 2.0 * radF + 2.0 * radQ;
  const double magnitude = 2.0 * (midF + midQ) + radii;
  return up(2.0 * radii + 18.0 * kU * magnitude) + 2.0 * kLibRelErr + 0x1p-999 +
         std::ldexp(1.0, 1 - beta);
}

/// The step's enclosures, each the intersection of every source taken so
/// far: log f and log q at the current point x and the proposed point y, and
/// W at each from its own bounds.
struct StepEnclosures {
  Interval fx = interval::kWhole;
  Interval qx = interval::kWhole;
  Interval fy = interval::kWhole;
  Interval qy = interval::kWhole;
  Interval wx = interval::kWhole;
  Interval wy = interval::kWhole;

  /// W(x), from log f(x) - log q(x) and W's own bounds.
  Interval weightCurrent() const {
    return interval::meet(interval::sub(fx, qx), wx);
  }
  /// W(y), likewise.
  Interval weightProposed() const {
    return interval::meet(interval::sub(fy, qy), wy);
  }
  /// log r = W(y) - W(x): [L-, L+], L- = W(y)'s lower end minus W(x)'s upper
  /// rounded down, L+ the mirror image rounded up.
  Interval logRatio() const {
    return interval::sub(weightProposed(), weightCurrent());
  }
};

/// What one step decided.
struct StepResult {
  double omega = 0.0;     ///< the row's value after the step
  bool accepted = false;  ///< the proposal was accepted
  bool closeCall = false; ///< no level decided; the current point is kept
  bool bounded = false;   ///< the closed-form bounds were taken
  bool cacheHit = false;  ///< log f at the current point came from the cache
  int level = 0;          ///< the last evaluator level taken
};

/// The step's decision from the current point x, the draw y and the
/// uniform, meeting each source into e, which may hold enclosures already.
/// A NaN or negative y is a close call. Otherwise prepare(), then the levels
/// in order, each level(l, e) meeting into e the evaluator's enclosures at
/// level l, until one decides; after the first level that leaves the step
/// undecided, bounds(e) meets in the closed-form bounds, once. Undecided
/// after every level keeps x as a close call. testWiden widens log r's
/// enclosure at every decision; 0 in every fit.
template <class Prepare, class Level, class Bounds>
StepResult decideStep(
  double x,
  double y,
  const UniformInterval& U,
  const LevelOrder& order,
  StepEnclosures& e,
  Prepare&& prepare,
  Level&& level,
  Bounds&& bounds,
  double testWiden = 0.0
) {
  StepResult res;
  res.omega = x;
  if (std::isnan(y) || y < 0.0) {
    res.closeCall = true;
    return res;
  }
  prepare();
  const Thresholds thresholds = U.thresholds();
  for (int i = 0; i < kNumLevels; ++i) {
    res.level = order.level[i];
    level(res.level, e);
    Verdict v = decide(interval::widened(e.logRatio(), testWiden), thresholds);
    if (v == Verdict::undecided && !res.bounded) {
      res.bounded = true;
      bounds(e);
      v = decide(interval::widened(e.logRatio(), testWiden), thresholds);
    }
    if (v == Verdict::accept) {
      res.omega = y;
      res.accepted = true;
      return res;
    }
    if (v == Verdict::reject)
      return res;
  }
  res.closeCall = true;
  return res;
}

/// One row's log f = log PG(b, psi) density at a point, carried from one
/// step to the next: the point as an exact double, the (b, psi) it was
/// computed at, the evaluator's finest level in it, and its enclosure as a
/// double-double midpoint and a radius, so that a point kept for many
/// sweeps does not widen by a rounding to double at each. It serves a step
/// only at that point and b, moved to the step's psi by
///
///   log f_{b,psi'}(x) = log f_{b,psi}(x) + b [lambda(|psi'| / 2) -
///                       lambda(|psi| / 2)] - (x / 2)(psi' - psi)(psi' + psi),
///
/// lambda = log cosh, exact. The move is made on the entry in place, and a
/// step re-stores it only where it narrowed the enclosure, so every read is a
/// valid enclosure whatever wrote the row's point in between.
class TargetCache {
public:
  /// Whether the entry holds log f at x > 0 with shape b: the same point
  /// (for a positive double, equal is the same bits) and the same b.
  bool holds(double x, double b) const {
    return level_ >= 0 && x == point_ && b == b_;
  }
  /// The evaluator's finest level in the entry; -1 when empty.
  int level() const { return level_; }

  /// Moves the entry to psi in place and returns its enclosure there, or the
  /// whole line, emptying the entry, where the move's bounds do not hold. The
  /// move is made in double-double: lambda(a') -
  /// lambda(a) = (a' - a) + log1p(e^{-2a'}) - log1p(e^{-2a}), a = |psi| / 2,
  /// with a' - a and psi' -+ psi exact. Each double-double operation and
  /// function is within at most 2^-99 relative of its result (ddouble.hpp,
  /// the log1p of an inexact e^{-2a} carrying at most its relative error
  /// again), so the move's error is at most 2^-99 times the magnitudes
  /// summed, |log f| before and after, b (|a' - a| + both log1p's) and
  /// |x (psi' - psi)(psi' + psi) / 2|; it is taken as 2^-95 times their
  /// sum as doubles. log1p(e^{-2a}) is taken as 0 past 2a = 650, an error
  /// under 2^-937 each, covered with underflow by (b + 1) 2^-930. The whole
  /// line where any of these is too large for the bounds to hold.
  Interval moveTo(double psi) {
    using namespace ddouble;
    const double a = 0.5 * std::fabs(psi_), aNew = 0.5 * std::fabs(psi);
    const DD da = twoSum(aNew, -a);
    const DD l = logOnePlusExpTwice(a), lNew = logOnePlusExpTwice(aNew);
    const DD logCosh = add(sub(da, l), lNew);
    const DD tilt =
      ldexp(mul(mul(twoSum(psi, -psi_), twoSum(psi, psi_)), point_), -1);
    const DD v = add(logF_, sub(mul(logCosh, b_), tilt));
    const double magnitude = std::fabs(logF_.hi) + std::fabs(v.hi) +
                             b_ * (std::fabs(da.hi) + l.hi + lNew.hi) +
                             std::fabs(tilt.hi);
    if (!(magnitude < 0x1p1000)) {
      level_ = -1;
      return interval::kWhole;
    }
    logF_ = v;
    rad_ = up(rad_ + up(0x1p-95 * magnitude + (b_ + 1.0) * 0x1p-930));
    psi_ = psi;
    return interval::add(
      interval::point(logF_.hi),
      Interval{
        interval::nextDown(logF_.lo - rad_),
        interval::nextUp(logF_.lo + rad_)
      }
    );
  }
  /// The radius of the entry's enclosure about its double-double midpoint.
  double radius() const { return rad_; }

  /// Holds logF, an enclosure of log f at x with shape b and psi from levels
  /// up to level; empties the entry where logF is not finite.
  void store(double x, double b, double psi, Interval logF, int level) {
    if (!std::isfinite(logF.lo) || !std::isfinite(logF.hi)) {
      level_ = -1;
      return;
    }
    logF_ = ddouble::ldexp(ddouble::twoSum(logF.lo, logF.hi), -1);
    rad_ = up(0.5 * interval::nextUp(logF.hi - logF.lo));
    point_ = x;
    b_ = b;
    psi_ = psi;
    level_ = level;
  }

private:
  /// log1p(e^{-2a}) for a >= 0, 0 past 2a = 650.
  static ddouble::DD logOnePlusExpTwice(double a) {
    if (2.0 * a > 650.0)
      return ddouble::DD{0.0, 0.0};
    return ddouble::log1p(ddouble::exp(ddouble::fromDouble(-2.0 * a)));
  }

  ddouble::DD logF_{0.0, 0.0};
  double rad_ = 0.0;
  double point_ = 0.0;
  double b_ = 0.0;
  double psi_ = 0.0;
  int level_ = -1;
};

/// The evaluators a step prepares, held across steps so their storage is
/// reused: the target's and the proposal's densities at the current point and
/// at the draw, and the closed-form bounds.
struct StepWorkspace {
  TargetDensity fx, fy;   ///< log f at the current point and at the draw
  GammaSumDensity qx, qy; ///< log q at the current point and at the draw
  StepBounds bounds;      ///< the closed-form bounds on f, q and W
};

/// One step for PG(b, psi) from the current point x > 0, finite: a proposal
/// draw y, a uniform interval, then the decision. An invalid proposal, or an
/// x that is not positive and finite, keeps x as a close call before any
/// draw. A draw of 0 or +inf stands for a true draw below 2^-1000 or at
/// least the largest double; no density is evaluated there, W's bound at it
/// enters with the closed-form bounds, and it is never accepted.
///
/// cache is the row's: where it holds log f at x and b, it is moved to psi,
/// and its enclosure stands for f(x)'s at each level up to the entry's, f(x)
/// evaluated only past it. A decided step leaves in it log f at the row's new
/// value; a kept x is re-stored only where a fresh level or the bounds
/// narrowed its enclosure. testWiden is decideStep's.
template <class WordSource>
StepResult stepRow(
  const Proposal& prop,
  double x,
  ext_rng* rng,
  WordSource& words,
  StepWorkspace& ws,
  TargetCache& cache,
  double testWiden = 0.0
) {
  if (!prop.valid() || !(x > 0.0) || !std::isfinite(x)) {
    StepResult res;
    res.omega = x;
    res.closeCall = true;
    return res;
  }
  const double y = prop.draw(rng);
  const UniformInterval U = drawUniformInterval(words);
  const bool interior = y > 0.0 && std::isfinite(y);

  StepEnclosures enclosures;
  int levelX = -1, levelY = -1;
  if (cache.holds(x, prop.shape())) {
    enclosures.fx = cache.moveTo(prop.psi());
    levelX = cache.level();
  }
  const int cachedLevel = levelX;
  const Interval moved = enclosures.fx;
  bool preparedX = false;

  auto prepare = [&]() {
    prop.density(ws.qx);
    ws.qx.prepare(x);
    if (interior) {
      ws.fy.setParameters(prop.shape(), prop.psi());
      ws.fy.prepare(y);
      prop.density(ws.qy);
      ws.qy.prepare(y);
    }
  };
  auto level = [&](int l, StepEnclosures& e) {
    using interval::enclosure;
    using interval::meet;
    if (l > cachedLevel) {
      if (!preparedX) {
        ws.fx.setParameters(prop.shape(), prop.psi());
        ws.fx.prepare(x);
        preparedX = true;
      }
      e.fx = meet(e.fx, enclosure(logDensity(ws.fx, l)));
      levelX = std::max(levelX, l);
    }
    e.qx = meet(e.qx, enclosure(logDensity(ws.qx, l)));
    if (interior) {
      e.fy = meet(e.fy, enclosure(logDensity(ws.fy, l)));
      e.qy = meet(e.qy, enclosure(logDensity(ws.qy, l)));
      levelY = std::max(levelY, l);
    }
  };
  auto bounds = [&](StepEnclosures& e) {
    using interval::meet;
    StepBounds& sb = ws.bounds;
    sb.build(prop);
    if (!sb.valid())
      return;
    e.fx = meet(e.fx, sb.logTarget(x));
    e.qx = meet(e.qx, sb.logProposal(x));
    e.wx = sb.logWeight(x);
    if (interior) {
      e.fy = meet(e.fy, sb.logTarget(y));
      e.qy = meet(e.qy, sb.logProposal(y));
      e.wy = sb.logWeight(y);
    } else {
      e.wy = Interval{
        -kInf,
        y == 0.0 ? sb.logWeightAtZeroUp() : sb.logWeightAtInfinityUp()
      };
    }
  };
  StepResult res = decideStep(
    x,
    y,
    U,
    levelOrder(prop.shape(), prop.numTerms()),
    enclosures,
    prepare,
    level,
    bounds,
    testWiden
  );
  res.cacheHit = cachedLevel >= 0;
  if (res.accepted)
    cache.store(y, prop.shape(), prop.psi(), enclosures.fy, levelY);
  else if (
    levelX > cachedLevel || enclosures.fx.lo > moved.lo ||
    enclosures.fx.hi < moved.hi
  )
    cache.store(x, prop.shape(), prop.psi(), enclosures.fx, levelX);
  return res;
}

} // namespace pgdensity
} // namespace bartcore

#endif // BARTCORE_PGSTEP_HPP
