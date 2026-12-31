// Times each way to draw a row's Polya-Gamma latent PG(b, psi), which is what
// the rule's edges (pgdraw.hpp's kRejectionAbsPsi and kPieceSize) are read off,
// in one process on one core:
//
// - split, the exact sum of floor(b) PG(1, psi) draws, plus one rejection draw
//   of the fraction where b is not whole (drawSplit);
// - rejection, one exact rejection draw of the whole shape, at log mean tries
//   b log1p(e^-|psi|) up to 3, which shows what a piece of that size costs;
// - pieces, the sum of rejection draws of the pieces the rule cuts the shape in
//   (drawPieces), from |psi| 2 on, and how many there are.
//
// Each cell is the least of five rounds, the ways taken in turn within a round.
// The rejection draw costs its tries and, from a mean of about e of them on,
// the evaluator's calls, so the grid crosses each shape with log-odds and with
// log mean tries.
//
// Usage: ./pg_region [seconds per measurement, default 0.05]
// Build: make pg_region (after an in-place package build).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include <external/random.h>

#include <bartcore/pgdraw.hpp>

namespace pg = bartcore::pgdensity;

namespace {

double now() {
  return std::chrono::duration<double>(
           std::chrono::steady_clock::now().time_since_epoch()
  )
    .count();
}

volatile double sink = 0.0;

/// The poll of a run nobody stops.
struct NoPoll {
  bool charge(long) { return false; }
};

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

/// The three ways' microseconds a row at (b, psi), a way that does not serve
/// the cell NAN.
void timeWays(double b, double psi, ext_rng* rng, double budget) {
  constexpr int rounds = 5;
  // the cells at 3 round to either side of it
  constexpr double maxLogTries = 3.01, minPiecesPsi = 2.0;
  pg::ExtRngWordSource words{rng};
  NoPoll poll;
  const double logTries = b * std::log1p(std::exp(-psi));
  const bool rejects = logTries <= maxLogTries, cuts = psi >= minPiecesPsi;
  pg::FreshDraw sum;
  double split = 1e300, rejection = 1e300, pieces = 1e300;
  for (int round = 0; round < rounds; ++round) {
    split = std::min(
      split,
      timeRound(
        [&] {
          pg::drawSplit(b, psi, rng, words, poll, 0.0, sum);
          sink = sum.omega;
        },
        budget
      )
    );
    if (rejects)
      rejection = std::min(
        rejection,
        timeRound(
          [&] { sink = pg::drawRejection(b, psi, rng, words, 0.0).omega; },
          budget
        )
      );
    if (cuts)
      pieces = std::min(
        pieces,
        timeRound(
          [&] {
            pg::drawPieces(b, psi, rng, words, poll, 0.0, sum);
            sink = sum.omega;
          },
          budget
        )
      );
  }
  std::printf(
    "%g %.3f %.3g %.0f | %.3f | %.3f | %.3f\n",
    b,
    psi,
    logTries,
    std::max(1.0, std::ceil(b / pg::rejectionPiece(psi))),
    1e6 * split,
    rejects ? 1e6 * rejection : NAN,
    cuts ? 1e6 * pieces : NAN
  );
  std::fflush(stdout);
}

} // namespace

int main(int argc, char** argv) {
  const double budget = argc > 1 ? std::atof(argv[1]) : 0.05;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, 20261215u);

  std::printf("# seconds per measurement %g\n", budget);
  std::printf(
    "# b psi log-mean-tries pieces | split | rejection | pieces (us a row)\n"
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
  ext_rng_destroy(rng);
  return 0;
}
