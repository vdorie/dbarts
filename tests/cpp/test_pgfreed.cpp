// The exact gate on freed rows: the rows main's evaluator leaves undecided
// past its decided range, which the closed-form bounds of pgbounds.hpp now
// decide (pgstep.hpp), against reference tables generated in mpmath
// (pgfreed_refs.inc):
//
// - the bounds' pins: past the evaluator's right edge, f's, q's and the
//   weight's bounds each hold the reference, the gaps reported, and so at x
//   0.1 to 1, where the lower bounds' corrections count;
// - the stay fraction: one step from x 1e5 at K 1 keeps x about as often as
//   the exact step's keep probability says, so no outright accept;
// - chains from stuck points and from main's cold starts: every chain leaves
//   its start, and the pooled values at step 10 match exact draws by
//   two-sample Kolmogorov-Smirnov, with no close call;
// - the rule's far reach: the mean draw where b |psi| >= 2^222, and steps
//   decided through the completed-square form at b 1, |psi| 1e18;
//
// and, as suites run only when named, for their cost (about 1.5, 1.75 and
// 0.1 core-hours):
//
// - slow-pgsmall, small shapes' cold starts: chains that leave within the
//   proven bound;
// - slow-pgcapped, the capped K: chains at K 1,024 against PG's closed-form
//   moments, close calls below 1e-3 a step;
// - slow-pgband: every step a close call in the band below the mean draw's
//   edge.
//
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include <external/random.h>

#include <bartcore/pgbounds.hpp>
#include <bartcore/pgdraw.hpp>
#include <bartcore/pgstep.hpp>

namespace {

namespace pg = bartcore::pgdensity;

struct BoundPin {
  double b, psi, x;
  int K;
  double fHi, fLo, qHi, qLo;
};
struct StayCell {
  double b, psi, x0, keep;
};

#include "pgfreed_refs.inc"

template <class T, std::size_t N>
constexpr std::size_t countOf(const T (&)[N]) {
  return N;
}

/// The signed distances of the double-double hi + lo inside [lower, upper]:
/// below, its distance above the lower end, and above, below the upper end.
double above(double lower, double refHi, double refLo) {
  return (refHi - lower) + refLo;
}
double below(double upper, double refHi, double refLo) {
  return (upper - refHi) - refLo;
}

/// Two-sample Kolmogorov-Smirnov: the statistic's asymptotic upper tail,
/// with Stephens's small-sample correction.
double ksTwoSample(std::vector<double> a, std::vector<double> b) {
  std::sort(a.begin(), a.end());
  std::sort(b.begin(), b.end());
  const double n = static_cast<double>(a.size());
  const double m = static_cast<double>(b.size());
  std::size_t i = 0, j = 0;
  double d = 0.0;
  while (i < a.size() && j < b.size()) {
    const double v = std::min(a[i], b[j]);
    while (i < a.size() && a[i] <= v)
      ++i;
    while (j < b.size() && b[j] <= v)
      ++j;
    d = std::max(d, std::fabs(i / n - j / m));
  }
  const double en = std::sqrt(n * m / (n + m));
  const double lambda = (en + 0.12 + 0.11 / en) * d;
  double p = 0.0;
  for (int k = 1; k <= 100; ++k) {
    const double t =
      2.0 * ((k % 2) ? 1.0 : -1.0) * std::exp(-2.0 * k * k * lambda * lambda);
    p += t;
    if (std::fabs(t) < 1e-12)
      break;
  }
  return std::min(1.0, std::max(0.0, p));
}

/// n exact draws of PG(b, psi), the split's: floor(b) units and the
/// fraction's rejection draw, a close call redrawn.
std::vector<double> exactDraws(double b, double psi, int n, ext_rng* rng) {
  pg::ExtRngWordSource words{rng};
  TallyPoll poll;
  std::vector<double> out;
  out.reserve(n);
  while (static_cast<int>(out.size()) < n) {
    pg::FreshDraw d;
    pg::drawSplit(b, psi, 0.0, rng, words, poll, 0.0, d);
    if (!d.closeCall)
      out.push_back(d.omega);
  }
  return out;
}

/// Independent chains of steps from x0 for one proposal, each its own row
/// with its own cache: how many left their start, the steps' accepts and
/// close calls, the time, and each chain's last value.
struct Chains {
  int left = 0;
  long steps = 0, accepted = 0, closeCalls = 0;
  double seconds = 0.0;
  std::vector<double> last;
};
Chains runChains(
  const pg::Proposal& prop,
  double x0,
  int numChains,
  int numSteps,
  ext_rng* rng
) {
  pg::ExtRngWordSource words{rng};
  pg::StepWorkspace ws;
  Chains c;
  c.last.reserve(numChains);
  const auto start = std::chrono::steady_clock::now();
  for (int i = 0; i < numChains; ++i) {
    pg::TargetCache cache;
    double x = x0;
    bool left = false;
    for (int s = 0; s < numSteps; ++s) {
      const pg::StepResult r = pg::stepRow(prop, x, rng, words, ws, cache);
      x = r.omega;
      left |= r.accepted;
      c.accepted += r.accepted;
      c.closeCalls += r.closeCall;
    }
    c.steps += numSteps;
    c.left += left;
    c.last.push_back(x);
  }
  c.seconds =
    std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
      .count();
  return c;
}

// ---------------------------------------------------------------------------

/// What the bounds make of a table of pins.
struct PinTally {
  int outside = 0, wrongK = 0, infiniteLower = 0, evaluatorDecided = 0;
  double gapF = 0.0, gapQ = 0.0, gapW = 0.0;
};

/// Builds each pin's bounds and counts the pins whose f, q or W bound misses
/// the reference, printing the first ten.
template <std::size_t N> PinTally tallyPins(const BoundPin (&pins)[N]) {
  PinTally t;
  for (const BoundPin& p : pins) {
    pg::Proposal prop(p.b, p.psi);
    t.wrongK += prop.numTerms() != p.K;
    pg::StepBounds sb;
    sb.build(prop);
    if (!sb.valid()) {
      ++t.outside;
      continue;
    }
    const pg::Interval f = sb.logTarget(p.x);
    const pg::Interval q = sb.logProposal(p.x);
    const pg::Interval w = sb.logWeight(p.x);
    // W's reference, log f - log q, as a double-double to its rounding
    const double wHi = p.fHi - p.qHi;
    const double wLo = ((p.fHi - wHi) - p.qHi) + (p.fLo - p.qLo);
    const bool held =
      above(f.lo, p.fHi, p.fLo) >= 0.0 && below(f.hi, p.fHi, p.fLo) >= 0.0 &&
      above(q.lo, p.qHi, p.qLo) >= 0.0 && below(q.hi, p.qHi, p.qLo) >= 0.0 &&
      above(w.lo, wHi, wLo) >= 0.0 && below(w.hi, wHi, wLo) >= 0.0;
    if (!held && t.outside++ < 10)
      std::printf(
        "FAIL: pgfreed: b %g psi %g x %g: log f %.17g in [%.17g, %.17g], log "
        "q %.17g in [%.17g, %.17g], W in [%.17g, %.17g]\n",
        p.b,
        p.psi,
        p.x,
        p.fHi,
        f.lo,
        f.hi,
        p.qHi,
        q.lo,
        q.hi,
        w.lo,
        w.hi
      );
    t.infiniteLower += !std::isfinite(f.lo) || !std::isfinite(q.lo);
    t.gapF = std::max(t.gapF, f.hi - f.lo);
    t.gapQ = std::max(t.gapQ, q.hi - q.lo);
    t.gapW = std::max(t.gapW, w.hi - w.lo);
    pg::TargetDensity fd(p.b, p.psi);
    fd.prepare(p.x);
    t.evaluatorDecided +=
      pg::logDensityThrough(fd, pg::kNumLevels - 1).finite();
  }
  return t;
}

/// Past the evaluator's right edge, f's, q's and W's bounds each hold the
/// reference; the lower ends are finite at every shape (below shape 1 by
/// the bounds' lower bound there).
void testBoundPins() {
  const PinTally t = tallyPins(kBoundPins);
  std::printf(
    "pgfreed bounds: %zu pins, %d outside, widest log f %.3g, log q %.3g, W "
    "%.3g; %d with a lower end not finite; the evaluator decides f at %d\n",
    countOf(kBoundPins),
    t.outside,
    t.gapF,
    t.gapQ,
    t.gapW,
    t.infiniteLower,
    t.evaluatorDecided
  );
  check(
    t.wrongK == 0,
    "pgfreed: the engine's K is the reference's at every pin"
  );
  check(
    t.outside == 0,
    "pgfreed: f's, q's and W's bounds hold the reference past the edge"
  );
  check(
    t.infiniteLower == 0,
    "pgfreed: f's and q's lower bounds are finite past the edge at every shape"
  );
}

/// At x 0.1 to 1, inside the decided range, the bounds still hold the
/// reference: there the lower bounds' corrections are far from 1, where past
/// the edge they round to it.
void testNearPins() {
  const PinTally t = tallyPins(kNearPins);
  std::printf(
    "pgfreed near pins: %zu pins, %d outside, widest log f %.3g, log q %.3g, "
    "W %.3g; %d with a lower end not finite\n",
    countOf(kNearPins),
    t.outside,
    t.gapF,
    t.gapQ,
    t.gapW,
    t.infiniteLower
  );
  check(
    t.wrongK == 0 && t.outside == 0,
    "pgfreed: f's, q's and W's bounds hold the reference at x 0.1 to 1"
  );
}

/// One step from x 1e5 at K 1: the number of 2,000 chains that keep x
/// against 2,000 P(keep | x), within binomial error. The reference keep is
/// checked against 1 - e^(-b D(psi, 1)), its limit as x grows: at x 1e5 it
/// is within 1.6e-6 of the limit below it at b 2.5, and above it at b 0.5.
void testStayFraction() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261215u);
  for (const StayCell& c : kStay) {
    pg::Proposal prop(c.b, c.psi, 1);
    const int n = 2000;
    const Chains r = runChains(prop, c.x0, n, 1, rng);
    const long stays = n - r.accepted - r.closeCalls;
    const double floor = -std::expm1(-c.b * pg::ruleD(c.psi, 1));
    const double sd = std::sqrt(n * c.keep * (1.0 - c.keep));
    std::printf(
      "pgfreed stay b=%g psi=%g from %g: %ld of %d stay, expected %.1f (sd "
      "%.1f), floor %.4f; %ld close calls\n",
      c.b,
      c.psi,
      c.x0,
      stays,
      n,
      n * c.keep,
      sd,
      floor,
      r.closeCalls
    );
    char what[128];
    std::snprintf(
      what,
      sizeof what,
      "pgfreed: at b=%g the steps from x 1e5 keep as often as the exact step",
      c.b
    );
    check(
      std::fabs(stays - n * c.keep) <= 4.0 * sd &&
        c.keep >= floor * (1.0 - 1e-5) && r.closeCalls == 0,
      what
    );
  }
  ext_rng_destroy(rng);
}

/// 2,000 chains of 10 steps from x0: every chain leaves, the last values
/// match exact draws, no close call. The steps accept at 0.96 or more here, so
/// ten forget the start.
void checkChainsFrom(
  double b,
  double psi,
  double x0,
  const char* start,
  ext_rng* rng
) {
  pg::Proposal prop(b, psi);
  const Chains r = runChains(prop, x0, 2000, 10, rng);
  const double p = ksTwoSample(r.last, exactDraws(b, psi, 4000, rng));
  std::printf(
    "pgfreed chains b=%g psi=%g from %s %g (K %d): %d of 2000 left, KS p "
    "%.3g, %ld close calls, acceptance %.3f, %.1f us a step\n",
    b,
    psi,
    start,
    x0,
    prop.numTerms(),
    r.left,
    p,
    r.closeCalls,
    static_cast<double>(r.accepted) / r.steps,
    1e6 * r.seconds / r.steps
  );
  char what[160];
  std::snprintf(
    what,
    sizeof what,
    "pgfreed: chains at b=%g psi=%g from %s all leave, match exact draws and "
    "make no close call",
    b,
    psi,
    start
  );
  check(r.left == 2000 && p >= 1e-3 && r.closeCalls == 0, what);
}

/// From stuck points past the edge, and from main's cold starts (0.25
/// max(b, 1) at a logistic row, b / 4 at a negative binomial row).
void testChains() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261216u);
  for (double b : {0.5, 2.5})
    for (double psi : {0.0, 8.0})
      checkChainsFrom(b, psi, 1e5, "stuck x", rng);
  for (double psi : {50.0, 150.0}) {
    checkChainsFrom(0.5, psi, 0.25, "logistic start", rng);
    checkChainsFrom(0.5, psi, 0.125, "nbinom start", rng);
    checkChainsFrom(2.5, psi, 0.625, "either start", rng);
  }
  ext_rng_destroy(rng);
}

/// Small shapes' cold starts, decided by Theorem left and its second-term
/// form: the current proposal does not promise to leave, so the chains that
/// leave within 50 steps from b / 4 at b 1e-5 are held to the proven bound,
/// 5.7%; the rest reported.
void testSmallShapes() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261217u);
  const int gated = 2000;
  const double bound = 0.057 * gated + 3.0 * std::sqrt(gated * 0.057 * 0.943);
  bool within = true;
  for (double b : {1e-5, 1e-10})
    for (double psi : {0.0, 1.0, 4.0})
      for (int start = 0; start < 2; ++start) {
        const double x0 = start == 0 ? 0.25 : 0.25 * b;
        // a step costs about 4 ms at 1e-5 and 90 ms at 1e-10, where the
        // chains are only reported
        const int n = b == 1e-5 ? gated : 100;
        pg::Proposal prop(b, psi);
        const Chains r = runChains(prop, x0, n, 50, rng);
        std::printf(
          "pgfreed small b=%g psi=%g from %g: %d of %d left within 50 steps, "
          "%ld close calls in %ld steps\n",
          b,
          psi,
          x0,
          r.left,
          n,
          r.closeCalls,
          r.steps
        );
        if (b == 1e-5 && start == 1)
          within &= r.left <= bound;
      }
  check(
    within,
    "pgfreed: at b 1e-5 the chains from b / 4 that leave within 50 steps are "
    "within the proven 5.7%"
  );
  ext_rng_destroy(rng);
}

/// The proposal at the capped K, 1,024 terms, at |psi| 1e5 and 1e6: 500
/// chains of 200 steps from the closed-form mean all leave, their last values
/// have PG's mean and variance, and close calls stay below 1e-3 a step; the
/// stay fraction from main's cold starts reported against its floor, and the
/// acceptance and cost at caps of 256 and 512.
void testCappedK() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261218u);
  for (double b : {0.5, 2.5})
    for (double psi : {1e5, 1e6}) {
      pg::Proposal prop(b, psi, pg::kCappedTerms);
      double mean, var;
      polyaGammaMoments(b, psi, mean, var);
      // a step costs about 27 ms at |psi| 1e5 and 4 ms at 1e6
      const int n = 500;
      const Chains r = runChains(prop, mean, n, 200, rng);
      double m = 0.0, v = 0.0;
      for (double x : r.last)
        m += x;
      m /= n;
      for (double x : r.last)
        v += (x - m) * (x - m);
      v /= n - 1;
      const double zMean = (m - mean) / std::sqrt(var / n);
      const double varRatio = v / var;
      const Chains cold = runChains(prop, 0.25 * std::max(b, 1.0), n, 1, rng);
      const double floor = -std::expm1(-b * pg::ruleD(psi, pg::kCappedTerms));
      std::printf(
        "pgfreed capped b=%g psi=%g: %d of %d left, mean %.2f sd off, "
        "variance ratio %.4f, acceptance %.3f, close calls %.2g a step, %.1f "
        "us a step; from the cold start %ld of %d stay (floor %.6f)\n",
        b,
        psi,
        r.left,
        n,
        zMean,
        varRatio,
        static_cast<double>(r.accepted) / r.steps,
        static_cast<double>(r.closeCalls) / r.steps,
        1e6 * r.seconds / r.steps,
        n - cold.accepted,
        n,
        floor
      );
      char what[128];
      std::snprintf(
        what,
        sizeof what,
        "pgfreed: at the capped K, b=%g psi=%g, chains leave with PG's moments",
        b,
        psi
      );
      check(
        r.left == n && std::fabs(zMean) <= 5.0 &&
          std::fabs(varRatio - 1.0) <= 5.0 * std::sqrt(2.0 / n) &&
          r.closeCalls < 1e-3 * r.steps,
        what
      );
      // smaller caps, for the cap's choice: acceptance and cost
      for (int K : {256, 512}) {
        const Chains c = runChains(pg::Proposal(b, psi, K), mean, 100, 20, rng);
        std::printf(
          "pgfreed capped b=%g psi=%g at K %d: acceptance %.3f, %ld close "
          "calls, %.1f us a step\n",
          b,
          psi,
          K,
          static_cast<double>(c.accepted) / c.steps,
          c.closeCalls,
          1e6 * c.seconds / c.steps
        );
      }
    }
  ext_rng_destroy(rng);
}

/// The rule's far reach: the mean draw where fl(b |psi|) >= 2^222, and the
/// completed-square form at b 1, |psi| 1e18 (about 90 ms a step).
void testFarReach() {
  auto none = [](double, double) { return true; };
  // b 0.5, |psi| 1e67 is just below the edge (b |psi| 5e66 against 2^222,
  // about 6.7e66), 1.4e67 just above it
  const double meanCells[][2] =
    {{0.5, 1.4e67}, {0.5, 2e154}, {0.5, 1e300}, {0x1p-100, 1e300}};
  bool means = true;
  for (const auto& c : meanCells)
    means &=
      pg::selectLatentDraw(c[0], c[1], false, none) == pg::LatentDraw::mean &&
      pg::meanDraw(c[0], c[1]) == std::max((0.5 * c[0]) / c[1], 0x1p-1074);
  check(
    means && pg::meanDraw(0x1p-100, 1e300) == 0x1p-1074 &&
      pg::selectLatentDraw(0.5, 1e67, false, none) != pg::LatentDraw::mean,
    "pgfreed: past b |psi| = 2^222 the row takes the mean draw, at least "
    "2^-1074"
  );

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261219u);
  double mean, var;
  polyaGammaMoments(1.0, 1e18, mean, var);
  const pg::Proposal prop(1.0, 1e18);
  const Chains square = runChains(prop, mean, 1, 50, rng);
  std::printf(
    "pgfreed far: b 1 psi 1e18, %ld accepted, %ld close calls in %ld steps\n",
    square.accepted,
    square.closeCalls,
    square.steps
  );
  check(
    square.closeCalls == 0 && square.accepted > 0,
    "pgfreed: at b 1, |psi| 1e18 steps from the mean decide with no close call"
  );
  // the bound that decides those steps, 1.4e-13 wide at the mean
  pg::StepBounds bounds;
  bounds.build(prop);
  const pg::Interval atMean = bounds.logTarget(mean);
  check(
    bounds.valid() && atMean.hi - atMean.lo <= 1e-12,
    "pgfreed: at b 1, |psi| 1e18 the closed-form bound on log f at the mean is "
    "within 1e-12"
  );
  ext_rng_destroy(rng);
}

/// The band below the mean draw's edge, past q's evaluator: at b 0.5,
/// |psi| 2e23 every step is a counted close call, each running every level
/// to its node limit at both points (minutes a step).
void testBand() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261220u);
  double mean, var;
  polyaGammaMoments(0.5, 2e23, mean, var);
  const Chains band = runChains(pg::Proposal(0.5, 2e23), mean, 1, 2, rng);
  std::printf(
    "pgfreed band: b 0.5 psi 2e23, %ld close calls in %ld steps, %.0f s a "
    "step\n",
    band.closeCalls,
    band.steps,
    band.seconds / band.steps
  );
  check(
    band.closeCalls == band.steps && band.last[0] == mean,
    "pgfreed: at b 0.5, |psi| 2e23 every step is a counted close call"
  );
  ext_rng_destroy(rng);
}

} // namespace

void runPgfreedTests() {
  testBoundPins();
  testNearPins();
  testStayFraction();
  testChains();
  testFarReach();
}

void runPgfreedSmallShapeTests() { testSmallShapes(); }

void runPgfreedCappedTests() { testCappedK(); }

void runPgfreedBandTests() { testBand(); }
