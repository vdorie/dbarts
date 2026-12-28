// Times each way to draw a row's Polya-Gamma latent PG(b, psi), which is what
// the rule's edges (pgdraw.hpp's kRejectionAbsPsi and kPieceSize, pgstep.hpp's
// kStepShapeFloor and stepPieces) are read off, in one process on one core:
//
// - split, the exact sum of floor(b) PG(1, psi) draws, plus one rejection draw
//   of the fraction where b is not whole (drawSplit);
// - rejection, one exact rejection draw of the whole shape, at log mean tries
//   b log1p(e^-|psi|) up to 3, which shows what a piece of that size costs;
// - pieces, the sum of rejection draws of the pieces the rule cuts the shape in
//   (drawPieces), from |psi| 2 on, and how many there are;
// - step, the accept-or-keep step in a running chain with the row's cache, its
//   proposal built at every step as a sweep builds it, started from the mean
//   and past a burn-in, so it carries the stationary mix of accepts, keeps,
//   cache hits and levels.
//
// The step meets the pieces where a row needs too many, from shapes of 1,000 to
// 1e6, and the units below the pieces' log-odds.
//
// Each cell is the least of five rounds, the ways taken in turn within a round.
// The rejection draw costs its tries and, from a mean of about e of them on,
// the evaluator's calls, so the grid crosses each shape with log-odds and with
// log mean tries. Then the time to decide log f and log q at the mean with the
// evaluator's levels in the order 0, 1, 2 and 2, 0, 1, by the proposal's K,
// which sets the K from which the step tries level 2 first.
//
// Usage: ./pg_region [seconds per measurement, default 0.05] [levels]; with
// levels, only the level order's times, on a finer grid.
// Build: make pg_region (after an in-place package build).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include <external/random.h>

#include <bartcore/pgbounds.hpp>
#include <bartcore/pgdensity.hpp>
#include <bartcore/pgdraw.hpp>
#include <bartcore/pgstep.hpp>

namespace pg = bartcore::pgdensity;

namespace {

double now() {
  return std::chrono::duration<double>(
           std::chrono::steady_clock::now().time_since_epoch()
  )
    .count();
}

double pgMean(double b, double psi) {
  return psi == 0.0 ? b / 4.0 : b * std::tanh(psi / 2.0) / (2.0 * psi);
}

volatile double sink = 0.0;

/// The poll of a run nobody stops.
struct NoPoll {
  bool charge(long) { return false; }
};

/// Mean seconds per call of fn, repeated until budget seconds pass (at least
/// 3 calls), the best of three such runs.
template <class Fn>
double timeIt(Fn fn, double budget) {
  double best = 1e300;
  for (int rep = 0; rep < 3; ++rep) {
    long n = 0;
    double t0 = now(), t = t0;
    while (n < 3 || t - t0 < budget / 3.0) {
      fn();
      ++n;
      if ((n & 7) == 0 || n < 8)
        t = now();
    }
    t = now();
    best = std::min(best, (t - t0) / n);
  }
  return best;
}

/// Seconds per call of fn over calls that fill budget seconds, at least one.
template <class Fn> double timeRound(Fn fn, double budget) {
  long n = 0;
  const double start = now();
  double elapsed;
  do {
    for (long block = n < 64 ? 1 : 64; block > 0; --block, ++n)
      fn();
    elapsed = now() - start;
  } while (elapsed < budget);
  return elapsed / n;
}

/// The four ways' microseconds a row at (b, psi), a way that does not serve
/// the cell NAN.
void timeWays(double b, double psi, ext_rng* rng, double budget) {
  constexpr int rounds = 5, burnIn = 20;
  // the cells at 3 round to either side of it
  constexpr double maxLogTries = 3.01, minStepShape = 100.0, minPiecesPsi = 2.0;
  pg::ExtRngWordSource words{rng};
  NoPoll poll;
  const double logTries = b * std::log1p(std::exp(-psi));
  const bool rejects = logTries <= maxLogTries, steps = b >= minStepShape,
             cuts = psi >= minPiecesPsi;
  pg::Proposal prop;
  pg::StepWorkspace ws;
  pg::TargetCache cache;
  double x = pgMean(b, psi);
  pg::FreshDraw sum;
  auto step = [&] {
    prop.build(b, psi);
    x = pg::stepRow(prop, x, rng, words, ws, cache).omega;
  };
  if (steps)
    for (int s = 0; s < burnIn; ++s)
      step();
  double split = 1e300, rejection = 1e300, pieces = 1e300, stepping = 1e300;
  for (int round = 0; round < rounds; ++round) {
    split = std::min(
      split,
      timeRound(
        [&] {
          pg::drawSplit(b, psi, 1.0, rng, words, poll, 0.0, sum);
          sink = sum.omega;
        },
        budget
      )
    );
    if (rejects)
      rejection = std::min(
        rejection,
        timeRound(
          [&] { sink = pg::drawRejection(b, psi, 1.0, rng, words, 0.0).omega; },
          budget
        )
      );
    if (cuts)
      pieces = std::min(
        pieces,
        timeRound(
          [&] {
            pg::drawPieces(b, psi, 1.0, rng, words, poll, 0.0, sum);
            sink = sum.omega;
          },
          budget
        )
      );
    if (steps)
      stepping = std::min(stepping, timeRound(step, budget));
  }
  std::printf(
    "%g %.3f %.3g %.0f | %.3f | %.3f | %.3f | %.3f\n",
    b,
    psi,
    logTries,
    std::max(1.0, std::ceil(b / pg::rejectionPiece(psi))),
    1e6 * split,
    rejects ? 1e6 * rejection : NAN,
    cuts ? 1e6 * pieces : NAN,
    steps ? 1e6 * stepping : NAN
  );
  std::fflush(stdout);
}

/// Seconds to enclose log f and log q at x through the levels in order until
/// both are finite, each level's enclosure met with the last, as the step
/// meets them.
double levelsUntilDecided(
  const pg::Proposal& prop, double x, const int (&order)[pg::kNumLevels],
  double budget
) {
  pg::TargetDensity f(prop.shape(), prop.psi());
  pg::GammaSumDensity q;
  prop.density(q);
  return timeIt(
    [&] {
      f.prepare(x);
      q.prepare(x);
      pg::Enclosure ef, eq;
      for (int level : order) {
        if (!ef.finite())
          ef = pg::logDensity(f, level);
        if (!eq.finite())
          eq = pg::logDensity(q, level);
        if (ef.finite() && eq.finite())
          break;
      }
      sink = sink + ef.mid + eq.mid;
    },
    budget
  );
}

} // namespace

int main(int argc, char** argv) {
  const double budget = argc > 1 ? std::atof(argv[1]) : 0.05;
  const bool levelsOnly = argc > 2 && std::string(argv[2]) == "levels";
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261215u);

  if (!levelsOnly) {
    std::printf("# seconds per measurement %g\n", budget);
    std::printf(
      "# b psi log-mean-tries pieces | split | rejection | pieces | step (us a "
      "row)\n"
    );
    // small shapes whole and not, as negative binomial rows and fractional
    // weights give them, then the shapes past them
    for (double b : {1.0,   1.5,   2.0,   2.5,   3.0,   3.5,   4.0,   5.0,
                     5.5,   8.0,   10.0,  10.5,  15.0,  20.0,  25.0,  30.0,
                     50.0,  100.0, 150.0, 200.0, 300.0, 500.0, 700.0, 1e3,
                     1.5e3, 2e3,   5e3,   1e4,   5e4,   1e5,   2e5,   5e5,
                     1e6}) {
      for (double psi :
           {0.0, 1.0, 2.0, 2.25, 2.5, 3.0, 3.25, 3.5, 4.0, 4.5, 5.0, 6.0, 8.0})
        timeWays(b, psi, rng, budget);
      for (double logTries :
           {3.0, 2.0, 1.5, 1.2, 1.0, 0.8, 0.5, 0.2, 0.1, 0.01}) {
        const double psi = -std::log(std::expm1(logTries / b));
        if (psi > 4.5)
          timeWays(b, psi, rng, budget);
      }
    }
  }

  // the level order's threshold: at the mean, levels 0, 1, 2 against 2, 0, 1
  std::printf("# level order at the mean: psi b K | 0, 1, 2 | 2, 0, 1 (us)\n");
  const int lowFirst[pg::kNumLevels] = {0, 1, 2};
  const int twoFirst[pg::kNumLevels] = {2, 0, 1};
  const std::vector<double> orderShapes =
    levelsOnly ? std::vector<double>{1e5, 2e5, 5e5, 1e6, 2e6, 5e6, 1e7}
               : std::vector<double>{1e5, 1e6, 1e7, 1e8};
  const std::vector<double> orderPsis =
    levelsOnly ? std::vector<double>{0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20}
               : std::vector<double>{0, 4, 8, 12, 15};
  for (double b : orderShapes) {
    for (double psi : orderPsis) {
      const pg::Proposal prop(b, psi);
      const double x = pgMean(b, psi);
      std::printf(
        "%g %g %d | %.2f | %.2f\n",
        psi,
        b,
        prop.numTerms(),
        1e6 * levelsUntilDecided(prop, x, lowFirst, budget),
        1e6 * levelsUntilDecided(prop, x, twoFirst, budget)
      );
      std::fflush(stdout);
    }
  }
  ext_rng_destroy(rng);
  return 0;
}
