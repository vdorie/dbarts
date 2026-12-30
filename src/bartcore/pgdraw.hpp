#ifndef BARTCORE_PGDRAW_HPP
#define BARTCORE_PGDRAW_HPP

// Draws of a Polya-Gamma latent PG(b, psi) that keep no state, and the rule
// that chooses among them and the accept-or-keep step.
//
// The rejection draw rests on the identity
//
//   f(x) = (1 + e^-|psi|)^b IG(x; b / (2|psi|), b^2 / 4) g(x),
//
// g = f_0 / a_0 in (0, 1] (pgbounds.hpp): a proposal Y from the inverse
// Gaussian is taken when a uniform U <= g(Y), so a try stops with
// probability exactly (1 + e^-|psi|)^-b and the value it stops at is
// PG(b, psi), independent of the row's old value. Where fl(b |psi|) < 2^-20
// the proposal is the Levy density b / (2 sqrt(2 pi y^3)) exp(-b^2 / (8y))
// and the tilt exp(-psi^2 y / 2) moves into the test. U <= g(Y) is decided
// on enclosures of log g(Y) against the thresholds of a 53-bit interval
// uniform; a try no enclosure decides is a close call, which keeps the row's
// old value and is counted. A test in plain doubles settles most tries first,
// each as the enclosures would.
//
// The distributions are closed under convolution in the shape, so a row is also
// the sum of independent draws whose shapes add up to b: by rejection, in
// pieces small enough that a draw takes few tries; or n = floor(b) units of
// PG(1, psi) by the package's alternating-series draw plus a fresh PG(b - n,
// psi) by rejection.

#include <algorithm>
#include <cmath>
#include <cstdint>

#include <external/random.h>

#include "pgbounds.hpp"
#include "pgdensity.hpp"

namespace bartcore {
namespace pgdensity {

/// fl(b |psi|) from which a row takes the mean draw: its spread there is far
/// below the doubles' spacing at its mean.
inline constexpr double kMeanDrawEdge = 0x1p222;
/// fl(b |psi|) below which the rejection draw proposes from the Levy density.
inline constexpr double kLevyEdge = 0x1p-20;
/// The shapes one rejection draw is stated for lie below this; every double from
/// it is a whole number.
inline constexpr double kWholeShapeEdge = 0x1p52;
/// The smallest positive double: a draw that rounds to 0 takes it, so a
/// latent stays positive and finite.
inline constexpr double kSmallestDraw = 0x1p-1074;

/// The mean draw: b tanh(|psi| / 2) / (2 |psi|) rounded, at least 2^-1074. It
/// serves where fl(b |psi|) >= 2^222: the variance is at most 2 / (b |psi|) of
/// the mean's square at any psi, so PG(b, psi) lies within a relative 2^-60 of
/// its mean except with probability below 2^-99. From |psi| 40 on, and so at
/// every b below 2^52, the tanh is 1 and the draw is within the rounding standard
/// of an exact one; below that it is a few roundings off.
inline double meanDraw(double b, double absPsi) {
  return std::max(0.5 * b * std::tanh(0.5 * absPsi) / absPsi, kSmallestDraw);
}

/// Whether the mean draw serves (b, |psi|).
inline bool inMeanRegion(double b, double absPsi) {
  return b * absPsi >= kMeanDrawEdge;
}

/// The rule's edges between the exact draws, round numbers read off their times
/// (benchmarks/README.md, pg_region). They decide the time a row takes, never
/// its distribution: every draw is exact at every (b, psi).
///
/// The least |psi| at which a shape over 1 takes rejection draws.
inline constexpr double kRejectionAbsPsi = 2.25;
/// The most b e^-|psi| of a rejection draw past that edge, which bounds the log
/// of its mean tries, b log(1 + e^-|psi|). At this size decideQuickly settles
/// nearly every try, so a draw costs one or two units whatever its shape.
inline constexpr double kPieceSize = 0.25;

/// The shape a row at log-odds of size \p absPsi is cut in pieces of: the
/// largest whole one whose b e^-|psi| is at most kPieceSize, or 1 where none
/// is; infinite where e^|psi| is.
inline double rejectionPiece(double absPsi) {
  return std::max(1.0, std::floor(kPieceSize * std::exp(absPsi)));
}

/// Whether rejection draws of the shape's pieces cost less than the split.
inline bool rejectionCostsLess(double b, double absPsi) {
  return absPsi >= kRejectionAbsPsi && b > 1.0;
}

/// How a row's latent is drawn.
enum class LatentDraw {
  nonFinite, ///< b or psi is not finite: no draw
  mean,      ///< the mean draw
  step,      ///< the accept-or-keep step from the row's current value
  rejection, ///< the sum of rejection draws of the shape's pieces
  split      ///< floor(b) units plus a rejection draw of the fraction
};

/// The one rule for a row of shape b > 0 at log-odds psi, tested in order: a b
/// or a psi that is not finite; the mean draw; the step where takesStep(b,
/// |psi|) says it costs less than the fresh draws, at an unmarked row only (a
/// marked row is owed a fresh draw); the rejection draws where
/// rejectionCostsLess; otherwise the split. It reads b, psi and the mark, never
/// the row's value, so each row's update keeps its conditional distribution.
template <class StepRegion>
LatentDraw
selectLatentDraw(double b, double psi, bool marked, StepRegion&& takesStep) {
  if (!std::isfinite(b) || !std::isfinite(psi))
    return LatentDraw::nonFinite;
  const double absPsi = std::fabs(psi);
  if (inMeanRegion(b, absPsi))
    return LatentDraw::mean;
  if (!marked && takesStep(b, absPsi))
    return LatentDraw::step;
  if (rejectionCostsLess(b, absPsi))
    return LatentDraw::rejection;
  return LatentDraw::split;
}

/// The inverse-Gaussian draw IG(b / (2|psi|), b^2 / 4) from a normal z and a
/// uniform u in (0, 1), for b < 2^52 and 2^-20 <= p = fl(b |psi|) < 2^222:
/// with v = z^2 and D = p + v + sqrt(v (v + 2p)), the smaller root
/// b (b / (2D)) where u (1 + p / D) <= 1, else the larger b (D / p) / |psi| / 2
/// (Michael, Schucany and Haas 1976, the mean b / (2|psi|) never formed). Each
/// root is within 8 units in its last place of the exact root from (z, u), the
/// choice exact but for u within 8 units of the tie.
inline double
inverseGaussianDraw(double b, double absPsi, double p, double z, double u) {
  const double v = z * z;
  const double s = std::sqrt(v * (v + 2.0 * p));
  const double D = (p + v) + s;
  const double x1 = p / D;
  if (u * (1.0 + x1) <= 1.0)
    return b * (b / (2.0 * D));
  return 0.5 * ((b * (D / p)) / absPsi);
}

/// The Levy draw (b / (2z))^2 with scale b^2 / 4, within 3 units in its last
/// place; +inf at z = 0 or past the largest double.
inline double levyDraw(double b, double z) {
  const double h = 0.5 * (b / std::fabs(z));
  return h * h;
}

/// One try's verdict, an undecided try kept by the draw as a close call, and
/// the work it took.
struct TryDecision {
  Verdict verdict = Verdict::undecided;
  int terms = 0;          ///< left-series terms formed
  int evaluatorCalls = 0; ///< calls of the contour evaluator of log f_0
};

/// Decides U <= g(y), or U <= exp(-psi^2 y / 2) g(y) under the Levy form, from
/// the uniform's thresholds, intersecting the enclosures of log g in order:
///
/// 1. where y >= 9 or y >= 1 + 2/b, the target's bounds at psi 0: the upper
///    end, and at b <= 1 the lower end; at b <= 1 and y >= 9 a try they leave
///    undecided stays undecided (a close call, which needs U below g, under
///    2^-53 there at b >= 1.1e-18);
/// 2. the left series from its least valid term, at most 64 terms;
/// 3. at b > 1, the contour evaluator of log f_0 less log a_0, level by level:
///    the backstop that ends a try the series leaves open. No try at the shapes
///    selectLatentDraw's rule draws by rejection is known to reach it.
///
/// So every try's work is bounded. g <= 1 caps the upper end; a draw of +inf
/// is rejected before any term is formed. testWiden widens every enclosure
/// by that much on each side, to provoke close calls in tests; 0 in every fit.
inline TryDecision decideTry(
  double b,
  double absPsi,
  bool levy,
  double y,
  const Thresholds& thresholds,
  double testWiden
) {
  using namespace interval;
  TryDecision d;
  if (!(y < kInf)) {
    d.verdict = Verdict::reject;
    return d;
  }
  // the Levy form's tilt psi^2 y / 2 as (|psi| / 2)(|psi| y), which neither
  // overflows before the product does nor forms 0 times inf at psi 0
  const bool tilted = levy && absPsi > 0.0;
  const Interval tilt =
    tilted ? mul(mul(point(0.5), point(absPsi)), mul(point(absPsi), point(y)))
           : point(0.0);
  Interval logG{-kInf, 0.0};
  auto judge = [&](double lo, double hi) {
    logG = meet(logG, Interval{lo, hi});
    return decide(
      widened(tilted ? sub(logG, tilt) : logG, testWiden),
      thresholds
    );
  };

  if (y >= 9.0 || y >= 1.0 + 2.0 / b) {
    const Interval closed = logGClosed(b, y);
    d.verdict = judge(closed.lo, closed.hi);
    if (d.verdict != Verdict::undecided || (b <= 1.0 && y >= 9.0))
      return d;
  }

  LeftSeries series;
  if (series.start(b, y)) {
    while (!series.done()) {
      series.next();
      d.terms = series.terms();
      const Interval logBracket = log(Interval{series.lower(), series.upper()});
      d.verdict = judge(logBracket.lo, logBracket.hi);
      if (d.verdict != Verdict::undecided)
        return d;
    }
  }

  if (b > 1.0) {
    TargetDensity f0(b, 0.0);
    f0.prepare(y);
    const Interval logA0 = logLeadTerm(b, y);
    ++d.evaluatorCalls;
    for (int level = 0; level < kNumLevels; ++level) {
      const Interval logRatio = sub(enclosure(logDensity(f0, level)), logA0);
      d.verdict = judge(logRatio.lo, logRatio.hi);
      if (d.verdict != Verdict::undecided)
        return d;
    }
  }
  d.verdict = Verdict::undecided;
  return d;
}

/// The absolute margin in g by which decideQuickly clears the uniform, wide
/// enough that decideTry settles each try decideQuickly does. In units of
/// 2^-53 it covers the rounding of decideQuickly's sums, at most 4,710, of
/// decideTry's, at most 146,000, and of the logs and thresholds decideTry
/// compares, at most 700. A wider one costs time alone, and at this one about
/// one try in 5e8 falls within it.
inline constexpr double kQuickMargin = 0x1p-30;
static_assert(
  kQuickMargin >= 152000 * 0x1p-53,
  "decideTry is not proven to settle what a narrower margin lets through"
);

/// decideTry's verdict at a testWiden of 0, or undecided, in plain doubles and
/// at most two exponentials, so a draw's value, tries and close calls are the
/// same with it as without. That holds at every b in (0, 2^52), finite psi and
/// y in (0, +inf], given a math library as accurate as pgbounds.hpp assumes.
///
/// g = 1 - t_1 + t_2 - ... with t_1 = (2 + b) exp(-(1 + b) / (2y)) and
///
///   t_n / t_(n-1) = (n - 1 + b)(2n + b) / (n (2n - 2 + b))
///                   * exp(-(2n - 1 + b) / (2y)).
///
/// 1 - t_1 is at most g everywhere. Each later partial sum is at most g at an
/// odd n and at least g at an even one where the terms fall from t_1 on: at
/// b <= 1 and y < 3, and at b > 1 where t_1 <= 1. The Levy form tests
/// exp(-s) g, s = psi^2 y / 2, which is at most g and at least g - s.
///
/// Past y = 3 at b <= 1, g < 2^-13, so a uniform from there up is rejected
/// with no exponential. At b = 1 that bound on g fails below y = 2.695. The
/// least b is there because decideTry leaves such a try a close call at b below
/// about 1e-18.
///
/// Fewer terms, and past y = 3 a larger least b or least uniform, would cost
/// time alone. The sums bracket g past y = 3 and at t_1 > 1 too, but decideTry
/// is not proven to settle the same tries there.
inline Verdict decideQuickly(
  double b,
  double absPsi,
  bool levy,
  double y,
  const UniformInterval& U
) {
  const double u = U.lower();
  if (b <= 1.0 && y >= 3.0)
    return b >= 0x1p-16 && u >= 0x1p-13 ? Verdict::reject : Verdict::undecided;

  const double tilt = levy ? (0.5 * absPsi) * (absPsi * y) : 0.0;
  double decay = std::exp(-(1.0 + b) / (2.0 * y));
  double term = (2.0 + b) * decay;
  double sum = 1.0 - term;
  if (u <= sum - tilt - kQuickMargin)
    return Verdict::accept;
  if (b > 1.0 && !(term <= 1.0 - kQuickMargin))
    return Verdict::undecided;

  const double decayStep = std::exp(-1.0 / y);
  for (int n = 2; n <= 6; ++n) {
    decay *= decayStep;
    term *= decay * (((n - 1 + b) * (2 * n + b)) / (n * (2 * n - 2 + b)));
    if (n % 2 == 0) {
      sum += term;
      if (u >= sum + kQuickMargin)
        return Verdict::reject;
    } else {
      sum -= term;
      if (u <= sum - tilt - kQuickMargin)
        return Verdict::accept;
    }
  }
  return Verdict::undecided;
}

/// A latent drawn without state: the value, whether a close call kept the
/// row's old value, and the rejection draw's tries.
struct FreshDraw {
  double omega = 0.0;
  bool closeCall = false;
  long tries = 0;
};

/// The exact rejection draw of PG(b, psi) for b < 2^52 and
/// fl(b |psi|) < 2^222, from oldOmega, the row's current value, which a
/// close call keeps. Each try takes a normal, under the inverse Gaussian a
/// uniform for the root, then a 53-bit interval uniform from two words. A try
/// ends the draw with probability (1 + e^-|psi|)^-b, times e^(-b |psi| / 2),
/// above 1 - 2^-21, under the Levy form, its smallest values included, which
/// end it at kSmallestDraw.
template <class WordSource>
FreshDraw drawRejection(
  double b,
  double absPsi,
  double oldOmega,
  ext_rng* rng,
  WordSource& words,
  double testWiden
) {
  const double p = b * absPsi;
  const bool levy = p < kLevyEdge;
  FreshDraw r;
  r.omega = oldOmega;
  for (;;) {
    ++r.tries;
    const double z = ext_rng_simulateStandardNormal(rng);
    double y;
    if (levy) {
      y = levyDraw(b, z);
    } else {
      const double u = ext_rng_simulateContinuousUniform(rng);
      y = inverseGaussianDraw(b, absPsi, p, z, u);
    }
    const UniformInterval U = drawUniformInterval(words);
    // A proposal that rounds to 0 is taken as the smallest draw, untested: the
    // tilt at that value can be 0, which would reject every try. A proposal its
    // own tilt rejects would be drawn again and round to 0 again but for a
    // chance that moves the draw's distribution by at most
    // (b |psi|)^2 / (4 pi), below 2^-43.
    if (y < kSmallestDraw) {
      r.omega = kSmallestDraw;
      return r;
    }
    // decideQuickly stands in for decideTry at a testWiden of 0 only
    Verdict verdict = testWiden > 0.0
                        ? Verdict::undecided
                        : decideQuickly(b, absPsi, levy, y, U);
    if (verdict == Verdict::undecided)
      verdict =
        decideTry(b, absPsi, levy, y, U.thresholds(), testWiden).verdict;
    if (verdict == Verdict::accept) {
      r.omega = y;
      return r;
    }
    if (verdict == Verdict::undecided) {
      r.closeCall = true;
      return r;
    }
  }
}

/// PG(b, psi), 0 < b < 2^1024 with fl(b |psi|) < 2^222, as the sum of
/// independent rejection draws of shape rejectionPiece(|psi|), the last of what
/// is left. A shape of 2^52 or more is first halved, which is exact, until it is
/// below that, and as many equal parts are drawn. The shapes of a part add up to
/// it exactly, and its loop ends, because a piece is whole and the part below
/// 2^53. Each piece charges \p poll its tries, a try costing about
/// a unit draw. A close call in any piece ends the draw and keeps \p oldOmega
/// for the whole row. False, with \p out unset, once \p poll asks to stop.
template <class WordSource, class Poll>
bool drawPieces(
  double b,
  double absPsi,
  double oldOmega,
  ext_rng* rng,
  WordSource& words,
  Poll& poll,
  double testWiden,
  FreshDraw& out
) {
  const double piece = rejectionPiece(absPsi);
  double part = b, partsLeft = 1.0;
  for (; part >= kWholeShapeEdge; part *= 0.5)
    partsLeft *= 2.0;
  FreshDraw sum;
  for (double left = part; left > 0.0;) {
    const double shape = std::min(piece, left);
    const FreshDraw d =
      drawRejection(shape, absPsi, oldOmega, rng, words, testWiden);
    if (poll.charge(d.tries))
      return false;
    sum.tries += d.tries;
    if (d.closeCall) {
      sum.omega = oldOmega;
      sum.closeCall = true;
      break;
    }
    sum.omega += d.omega;
    left -= shape;
    if (left == 0.0 && --partsLeft > 0.0)
      left = part;
  }
  out = sum;
  return true;
}

/// n units of PG(1, psi), their sum in \p sum, each charged to \p poll. False,
/// with \p sum short, once \p poll asks to stop.
template <class Poll>
inline bool
drawUnits(std::uint64_t n, double psi, ext_rng* rng, Poll& poll, double& sum) {
  sum = 0.0;
  for (std::uint64_t unit = 0; unit < n; ++unit) {
    sum += ext_rng_simulatePolyaGamma(rng, psi);
    if (poll.charge(1))
      return false;
  }
  return true;
}

/// The split's draw of PG(b, psi), b > 0 with fl(phi |psi|) < 2^222 for the
/// fraction phi (the rejection draw's range): n = floor(b) units of PG(1,
/// psi), then where phi = b - n > 0 the rejection draw of PG(phi, psi), the two
/// added. No unit is drawn at n = 0, and a whole shape draws the units alone,
/// as the package's sum does. Each unit and each try charges \p poll one. A
/// close call in the fraction keeps oldOmega for the whole row. False, with out
/// unset, once \p poll asks to stop.
template <class WordSource, class Poll>
bool drawSplit(
  double b,
  double psi,
  double oldOmega,
  ext_rng* rng,
  WordSource& words,
  Poll& poll,
  double testWiden,
  FreshDraw& out
) {
  // b - whole is exact: below 2^52 the two share an exponent or whole is 0, and
  // from there b is whole
  const double whole = std::floor(b);
  // the cast's range ends short of 2^64; 2^63 units take ten thousand years
  const std::uint64_t n = static_cast<std::uint64_t>(std::min(whole, 0x1p63));
  const double phi = b - whole;
  double sum;
  if (!drawUnits(n, psi, rng, poll, sum))
    return false;
  FreshDraw fraction;
  if (phi > 0.0) {
    fraction =
      drawRejection(phi, std::fabs(psi), oldOmega, rng, words, testWiden);
    if (poll.charge(fraction.tries))
      return false;
  }
  out = fraction;
  if (!fraction.closeCall)
    out.omega += sum;
  return true;
}

} // namespace pgdensity
} // namespace bartcore

#endif // BARTCORE_PGDRAW_HPP
