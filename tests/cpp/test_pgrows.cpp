// The per-row Polya-Gamma draw (pgrows.hpp) and the loops that call it:
//
// - PolyaGammaRows alone: the case each row takes under the rule and under
//   each forced method, the unit sum drawn ahead of the rule where the rule
//   would give it, what each case counts and charges to the poll, the
//   forced rejection draw's refusal past four mean tries, a close call
//   keeping the row's value, a stop leaving the row and the counts as they
//   were, and the test settings' lazy step;
// - the response classes' loops with the fits held fixed: rows of few tries
//   drawn by the rejection draw, bitwise the forced draw's; fractional rows
//   below the crossover by the split; whole rows below it bitwise as the sum
//   of units; rows above it stepping from their values once unmarked; a
//   close call keeping the row marked; a cancel falling on the step's
//   charge; a refusal keeping or putting back the rows; and the draws'
//   moments at shapes 0.5 and 2.5 against PG(b, psi)'s, and the row draw's
//   on both sides of the step's floors, a row whose log-odds cross the one
//   they turn on included;
// - a sampler: the collapsed scale move's sweeps drawing every row fresh, a
//   refusal putting the move back, and on two threads the level move's
//   chain drawing fresh while the other steps;
// - setData keeping each row's latent at an unchanged row count, through
//   each response class and, as a start no draw reads, through a sampler;
//   and a fractional row's shape dropping from 40,000.5 to 0.5 drawn fresh;
// - a multinomial fit's rows: the draw each takes at the rule's edges, always a
//   fresh one, whatever changed since the last sweep, a close call drawn again.
//
// Each case owns its generators and draws nothing from the shared runif01
// stream.

#include "common.hpp"

#include <bartcore/pgrows.hpp>

#include <cstdint>
#include <stdexcept>

namespace {

namespace pg = bartcore::pgdensity;

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

bool sameBits(const double* a, const double* b, std::size_t n) {
  return std::memcmp(a, b, n * sizeof(double)) == 0;
}

ext_rng* seeded(std::uint32_t seed) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, nullptr);
  ext_rng_setSeed(rng, seed);
  return rng;
}

/// Whether two generators are at the same point of the same stream; draws
/// one uniform from each.
bool sameStream(ext_rng* a, ext_rng* b) {
  return sameBits(
    ext_rng_simulateContinuousUniform(a),
    ext_rng_simulateContinuousUniform(b)
  );
}

/// A poll that tallies its charges and asks to stop at the charge numbered
/// stopAt (never at 0).
struct TallyPoll {
  long charged = 0, calls = 0, stopAt = 0;
  bool charge(long draws) {
    charged += draws;
    return ++calls == stopAt;
  }
};

bool sameCounts(const LatentStepCounts& a, const LatentStepCounts& b) {
  return a.steps == b.steps && a.rejections == b.rejections &&
         a.rejectionSplits == b.rejectionSplits && a.closeCalls == b.closeCalls;
}

LatentStepCounts
countsOf(
  std::uint64_t steps,
  std::uint64_t rejections,
  std::uint64_t rejectionSplits,
  std::uint64_t closeCalls
) {
  LatentStepCounts counts;
  counts.steps = steps;
  counts.rejections = rejections;
  counts.rejectionSplits = rejectionSplits;
  counts.closeCalls = closeCalls;
  return counts;
}

/// One draw by \p rows from \p omega; the draw, the value and the poll's
/// tally are left for the caller.
RowDraw drawOne(
  PolyaGammaRows& rows,
  ext_rng* rng,
  TallyPoll& poll,
  double b,
  double psi,
  bool marked,
  double& omega
) {
  return rows.draw(7, b, psi, marked, rng, poll, omega);
}

// ---- PolyaGammaRows --------------------------------------------------------

/// Each case of the rule once, from a fresh object: what it counts, what it
/// charges, and that a whole row's split is the sum of its units, bitwise.
void testRuleCases() {
  ext_rng* rng = seeded(11u);
  ext_rng* hand = seeded(11u);
  PolyaGammaRows rows;
  TallyPoll poll;
  double omega = 0.25;
  RowDraw drawn = drawOne(rows, rng, poll, 2.0, kNaN, false, omega);
  check(
    drawn == RowDraw::drawn && std::isnan(omega) &&
      sameCounts(rows.counts(), {}) && sameStream(rng, hand),
    "pgrows: a non-finite psi gives NaN and draws no number"
  );
  drawn = drawOne(rows, rng, poll, 2.0, -kInf, true, omega);
  check(
    drawn == RowDraw::drawn && std::isnan(omega),
    "pgrows: psi -inf gives NaN"
  );

  omega = 0.25;
  drawn = drawOne(rows, rng, poll, 1.0, 0x1p222, false, omega);
  check(
    drawn == RowDraw::drawn && omega == 0x1p-223 &&
      sameCounts(rows.counts(), {}) && sameStream(rng, hand),
    "pgrows: past b |psi| 2^222 the mean draw, no number drawn"
  );

  // the tries are read off the same draw made on a twin stream: from the first
  // seed whose draw takes more than one, rng left at that seed's start
  pg::ExtRngWordSource handWords{hand};
  auto drawOfManyTries = [&](std::uint32_t seed, auto draw) {
    pg::FreshDraw drawnByHand;
    do {
      ext_rng_setSeed(rng, seed);
      ext_rng_setSeed(hand, seed++);
      drawnByHand = draw();
    } while (drawnByHand.tries < 2);
    return drawnByHand;
  };
  auto splitByHand = [&](double b) {
    return [&, b] {
      pg::FreshDraw split;
      pg::drawSplit(
        b,
        0.5,
        omega,
        hand,
        handWords,
        [] { return false; },
        0.0,
        split
      );
      return split;
    };
  };
  poll = TallyPoll();
  const pg::FreshDraw rejected = drawOfManyTries(12u, [&] {
    return pg::drawRejection(80.0, 4.5, omega, hand, handWords, 0.0);
  });
  drawn = drawOne(rows, rng, poll, 80.0, 4.5, false, omega);
  check(
    drawn == RowDraw::drawn && sameBits(omega, rejected.omega) &&
      sameCounts(rows.counts(), countsOf(0, 1, 0, 0)) && poll.calls == 1 &&
      poll.charged == 16 * rejected.tries,
    "pgrows: a row of many units and few mean tries takes one rejection draw, "
    "charged once, 16 units a try"
  );

  poll = TallyPoll();
  drawn = drawOne(rows, rng, poll, 2e3, 0.5, false, omega);
  check(
    drawn == RowDraw::drawn &&
      sameCounts(rows.counts(), countsOf(1, 1, 0, 0)) && poll.calls == 1 &&
      poll.charged == 1024,
    "pgrows: past the crossover an unmarked row steps, charged 1024 units"
  );

  // a marked whole row past the crossover: the sum, counted nowhere,
  // charged a unit at a time, bitwise main's units
  poll = TallyPoll();
  ext_rng_setSeed(rng, 12u);
  ext_rng_setSeed(hand, 12u);
  drawn = drawOne(rows, rng, poll, 2e3, 0.5, true, omega);
  double sum = 0.0;
  for (int i = 0; i < 2000; ++i)
    sum += ext_rng_simulatePolyaGamma(hand, 0.5);
  check(
    drawn == RowDraw::drawn && sameBits(omega, sum) && sameStream(rng, hand) &&
      sameCounts(rows.counts(), countsOf(1, 1, 0, 0)) && poll.calls == 2000 &&
      poll.charged == 2000,
    "pgrows: a marked row past the crossover is the sum of its units"
  );

  // the split's charge, exactly: a unit at a time, then the fraction's tries
  // once
  poll = TallyPoll();
  pg::FreshDraw split = drawOfManyTries(13u, splitByHand(2.5));
  drawn = drawOne(rows, rng, poll, 2.5, 0.5, false, omega);
  check(
    drawn == RowDraw::drawn && sameBits(omega, split.omega) &&
      sameCounts(rows.counts(), countsOf(1, 1, 1, 0)) && poll.calls == 3 &&
      poll.charged == 2 + 16 * split.tries,
    "pgrows: a fractional row below the crossover takes the split, "
    "counted, charged its two units and then its fraction's tries"
  );
  poll = TallyPoll();
  split = drawOfManyTries(14u, splitByHand(0.5));
  drawn = drawOne(rows, rng, poll, 0.5, 0.5, false, omega);
  check(
    drawn == RowDraw::drawn && sameBits(omega, split.omega) &&
      sameCounts(rows.counts(), countsOf(1, 1, 2, 0)) && poll.calls == 1 &&
      poll.charged == 16 * split.tries,
    "pgrows: a row below shape 1 draws only the fraction, charged its tries"
  );
  drawn = drawOne(rows, rng, poll, 1000.5, 0.5, false, omega);
  check(
    sameCounts(rows.counts(), countsOf(2, 1, 2, 0)),
    "pgrows: a fractional row past the crossover steps"
  );

  // the test-only region scale: the crossover is at shape 1,000, so scaled by
  // 40 a row of shape 30 (1,200) steps and one of 20 (800) takes the units;
  // unscaled, neither steps. Past a log-odds of 3 the crossover is at 700, so
  // there the row of shape 20 steps and one of 17 (680) takes the units
  drawn = drawOne(rows, rng, poll, 30.0, 0.0, false, omega);
  drawn = drawOne(rows, rng, poll, 20.0, 0.0, false, omega);
  const bool unscaled = sameCounts(rows.counts(), countsOf(2, 1, 2, 0));
  rows.setTestSettings(LatentTestSettings{.regionScale = 40.0});
  drawn = drawOne(rows, rng, poll, 20.0, 0.0, false, omega);
  const bool belowEdge = sameCounts(rows.counts(), countsOf(2, 1, 2, 0));
  drawn = drawOne(rows, rng, poll, 30.0, 0.0, false, omega);
  check(
    unscaled && belowEdge && sameCounts(rows.counts(), countsOf(3, 1, 2, 0)),
    "pgrows: the region scale moves the crossover to a scaled shape"
  );
  drawn = drawOne(rows, rng, poll, 17.0, 3.5, false, omega);
  const bool belowLeast = sameCounts(rows.counts(), countsOf(3, 1, 2, 0));
  drawn = drawOne(rows, rng, poll, 20.0, -3.5, false, omega);
  check(
    belowLeast && sameCounts(rows.counts(), countsOf(4, 1, 2, 0)),
    "pgrows: the region scale moves the crossover past a log-odds of 3 too"
  );
  rows.setTestSettings(LatentTestSettings{});
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
  printf("ok: pgrows, the rule's cases\n");
}

/// draw() sums a row's units without asking the rule where the rule's answer
/// is the whole split: on a grid across the edges of that shortcut, shapes
/// about 1, 8, the step's two floors and a marked row's least large shape and
/// log-odds about the one the floor turns on, the rejection draw's edge and
/// limits and, for the shapes below 8, the mean draw's, each row takes the case
/// selectLatentDraw gives it, and a split is drawSplit's, bitwise and charge
/// for charge.
void testUnitSumEdges() {
  const double edge = pg::kRejectionAbsPsi, below = std::nextafter(edge, 0.0);
  bool cases = true, splits = true;
  int numSplits = 0, numOthers = 0;
  for (double b :
       {0.5,
        1.0,
        1.5,
        2.0,
        7.0,
        7.5,
        8.0,
        20.0,
        25.0,
        699.0,
        700.0,
        999.0,
        999.5,
        1000.0,
        1001.0,
        1200.0,
        4999.0,
        5000.0})
    for (double psi :
         {0.0,
          -2.0,
          3.0,
          std::nextafter(-3.0, -4.0),
          below,
          -below,
          edge,
          -5.0,
          7.42,
          12.0,
          0x1p218,
          0x1p219,
          0x1p220,
          0x1p222})
      for (bool marked : {false, true}) {
        ext_rng* rng = seeded(15u);
        ext_rng* hand = seeded(15u);
        PolyaGammaRows rows;
        TallyPoll poll, handPoll;
        double omega = 0.25 * b;
        pg::FreshDraw split;
        const pg::LatentDraw answer =
          pg::selectLatentDraw(b, psi, marked, pg::stepCostsLess);
        const bool isSplit = answer == pg::LatentDraw::split;
        if (isSplit) {
          pg::ExtRngWordSource words{hand};
          pg::drawSplit(
            b,
            psi,
            omega,
            hand,
            words,
            [&handPoll] { return handPoll.charge(1); },
            0.0,
            split
          );
          if (split.tries > 0)
            handPoll.charge(16 * split.tries);
        }
        drawOne(rows, rng, poll, b, psi, marked, omega);
        cases = cases &&
                sameCounts(
                  rows.counts(),
                  countsOf(
                    answer == pg::LatentDraw::step,
                    answer == pg::LatentDraw::rejection,
                    isSplit && b != std::floor(b),
                    0
                  )
                );
        if (isSplit) {
          splits = splits && sameBits(omega, split.omega) &&
                   sameStream(rng, hand) && poll.calls == handPoll.calls &&
                   poll.charged == handPoll.charged;
        } else {
          // every other draw is charged once, a sum once a unit
          cases = cases && poll.calls == 1;
        }
        ++(isSplit ? numSplits : numOthers);
        ext_rng_destroy(rng);
        ext_rng_destroy(hand);
      }
  check(
    cases && numSplits > 0 && numOthers > 0,
    "pgrows: each row takes the case the rule gives it"
  );
  check(splits, "pgrows: a split row is the split, bitwise, charged as it is");
  bool marksMatter = true;
  const PolyaGammaRows rows;
  for (double b : {1.0, 699.5, 700.0, 999.5, 1000.0, 1200.0})
    marksMatter = marksMatter &&
                  rows.canStep(b) ==
                    (pg::stepCostsLess(b, 0.0) || pg::stepCostsLess(b, below));
  check(
    marksMatter,
    "pgrows: a row's mark is read where its shape can step at some log-odds"
  );
  printf("ok: pgrows, the edges of the unit sum\n");
}

/// A row of shape 0 is the empty sum under every method, marked or not, at
/// any log-odds: 0, no number drawn, nothing charged or counted.
void testEmptySum() {
  bool empty = true;
  for (LatentMethod method : {LatentMethod::rule, LatentMethod::step,
                              LatentMethod::rejection, LatentMethod::split})
    for (double psi : {0.0, -3.0, pg::kRejectionAbsPsi, 40.0, -1e300})
      for (bool marked : {false, true}) {
        ext_rng* rng = seeded(16u);
        ext_rng* untouched = seeded(16u);
        PolyaGammaRows rows;
        rows.setMethod(method);
        TallyPoll poll;
        double omega = 0.5;
        empty = empty &&
                drawOne(rows, rng, poll, 0.0, psi, marked, omega) ==
                  RowDraw::drawn &&
                sameBits(omega, 0.0) && sameStream(rng, untouched) &&
                poll.charged == 0 &&
                sameCounts(rows.counts(), LatentStepCounts{});
        ext_rng_destroy(rng);
        ext_rng_destroy(untouched);
      }
  check(empty, "pgrows: a row of shape 0 is the empty sum, 0, under every "
               "method and at any log-odds");
}

/// The forced methods: the split at every finite row, bitwise the units
/// even where the rule takes the rejection or the mean draw; the rejection draw
/// outside the mean draw's region, refused past four mean tries with the row
/// named; the step at every unmarked row outside the mean draw's, the rejection
/// draw's rows included, a marked row taking the rule without it.
void testForcedMethods() {
  ext_rng* rng = seeded(21u);
  ext_rng* hand = seeded(21u);
  PolyaGammaRows rows;
  TallyPoll poll;
  double omega = 0.25;

  rows.setMethod(LatentMethod::split);
  for (double psi : {12.0, 0x1p222}) {
    drawOne(rows, rng, poll, 8.0, psi, false, omega);
    double sum = 0.0;
    for (int i = 0; i < 8; ++i)
      sum += ext_rng_simulatePolyaGamma(hand, psi);
    check(
      sameBits(omega, sum) && sameStream(rng, hand) &&
        sameCounts(rows.counts(), {}),
      "pgrows: the forced split draws a whole row as its units"
    );
  }
  drawOne(rows, rng, poll, 2.0, kInf, false, omega);
  check(
    std::isnan(omega) && sameStream(rng, hand),
    "pgrows: the forced split leaves a non-finite psi NaN"
  );

  rows.setMethod(LatentMethod::rejection);
  drawOne(rows, rng, poll, 2.0, 1.0, false, omega);
  check(
    sameCounts(rows.counts(), countsOf(0, 1, 0, 0)),
    "pgrows: the forced rejection draw at b 2, psi 1 (mean tries 1.87)"
  );
  drawOne(rows, rng, poll, 1.0, 0x1p222, false, omega);
  check(
    omega == 0x1p-223 && sameCounts(rows.counts(), countsOf(0, 1, 0, 0)),
    "pgrows: the forced rejection draw keeps the mean draw's region"
  );
  // log 4 at b 2: log1p(e^-psi) = log 2, psi = 0, the last row it takes
  drawOne(rows, rng, poll, 2.0, 0.0, false, omega);
  bool refused = false, named = false;
  const double before = omega;
  try {
    drawOne(rows, rng, poll, 2.0 + 0x1p-50, 0.0, false, omega);
  } catch (const LatentDrawRefused& e) {
    refused = e.row == 7;
    named = std::strncmp(e.what(), "row 8:", 6) == 0;
  }
  check(
    sameCounts(rows.counts(), countsOf(0, 2, 0, 0)) && refused && named &&
      sameBits(omega, before),
    "pgrows: the forced rejection draw takes four mean tries and refuses "
    "past them, naming the row"
  );

  rows.setMethod(LatentMethod::step);
  drawOne(rows, rng, poll, 2.0, 1.0, false, omega);
  drawOne(rows, rng, poll, 8.0, 12.0, false, omega);
  check(
    sameCounts(rows.counts(), countsOf(2, 2, 0, 0)),
    "pgrows: the forced step below the crossover and at the rejection draw's "
    "rows"
  );
  drawOne(rows, rng, poll, 2.0, 1.0, true, omega);
  drawOne(rows, rng, poll, 8.0, 12.0, true, omega);
  drawOne(rows, rng, poll, 1.0, 0x1p222, false, omega);
  check(
    sameCounts(rows.counts(), countsOf(2, 3, 0, 0)) && omega == 0x1p-223,
    "pgrows: under the forced step a marked row takes the rule without "
    "it, and the mean draw keeps its region"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
  printf("ok: pgrows, the forced methods\n");
}

/// Under the test widening a close call keeps the row's value and is
/// counted, in each case that decides; a stop at a draw's
/// charge leaves the row and the counts as they were, for each case.
void testCloseCallsAndStops() {
  ext_rng* rng = seeded(31u);
  PolyaGammaRows rows;
  TallyPoll poll;
  rows.setTestSettings(LatentTestSettings{.widen = 1e300});
  double omega = 0.25;
  RowDraw drawn = drawOne(rows, rng, poll, 8.0, 12.0, false, omega);
  RowDraw drawnSplit = drawOne(rows, rng, poll, 2.5, 1.0, false, omega);
  RowDraw drawnStep = drawOne(rows, rng, poll, 2e3, 0.5, false, omega);
  check(
    drawn == RowDraw::closeCall && drawnSplit == RowDraw::closeCall &&
      drawnStep == RowDraw::closeCall && omega == 0.25 &&
      sameCounts(rows.counts(), countsOf(1, 1, 1, 3)),
    "pgrows: close calls of the rejection draw, the split and the step "
    "keep the row's value, counted"
  );
  rows.setTestSettings(LatentTestSettings{.widen = 0.0});

  struct Stop {
    double b, psi;
    long stopAt;
  };
  const Stop stops[] = {
    {8.0, 12.0, 1},
    {2.0, 12.0, 2},
    {2e3, 0.5, 1},
    {2.5, 1.0, 2},
    {2.5, 1.0, 3},
    {0.5, 1.0, 1},
    {3.0, 1.0, 2},
    {1.0, 0x1p222, 1},
    {1.0, kNaN, 1}
  };
  for (const Stop& s : stops) {
    TallyPoll stopping;
    stopping.stopAt = s.stopAt;
    const LatentStepCounts before = rows.counts();
    omega = 0.25;
    drawn = drawOne(rows, rng, stopping, s.b, s.psi, false, omega);
    check(
      drawn == RowDraw::stopped && omega == 0.25 &&
        sameCounts(rows.counts(), before),
      "pgrows: a stop leaves the row and the counts as they were"
    );
  }
  ext_rng_destroy(rng);
  printf("ok: pgrows, close calls and stops\n");
}

// ---- the response classes --------------------------------------------------

constexpr std::size_t loopN = 24;

/// Log-odds for loopN rows: \p center plus a small spread, alternating sign
/// where \p alternate.
std::vector<double> logOdds(double center, bool alternate) {
  std::vector<double> psi(loopN);
  for (std::size_t i = 0; i < loopN; ++i) {
    double v = center + 0.05 * static_cast<double>(i % 5);
    psi[i] = alternate && i % 2 == 1 ? -v : v;
  }
  return psi;
}

std::vector<double>
cycled(std::initializer_list<double> values, std::size_t n = loopN) {
  std::vector<double> out(n);
  std::size_t i = 0;
  for (std::size_t j = 0; j < n; ++j, ++i) {
    if (i == values.size())
      i = 0;
    out[j] = values.begin()[i];
  }
  return out;
}

std::vector<double> binaryRows(std::size_t n = loopN) {
  std::vector<double> y(n);
  for (std::size_t i = 0; i < n; ++i)
    y[i] = static_cast<double>(i % 2);
  return y;
}

/// Rows at log-odds +-12 plus a small fit, every shape one the rejection draw
/// takes: the rule draws each by the rejection draw, bitwise the forced draw's,
/// with no step and no split; logistic at whole and fractional weights,
/// binomial rows and a fixed-shape nbinom.
void testRejectionRows() {
  const std::vector<double> y = binaryRows(), counts = cycled({0, 1, 2, 3});
  const std::vector<double> whole = cycled({8, 20, 50}),
                            fractional = cycled({0.5, 2.5, 1.25}),
                            trials = cycled({1, 2});
  const std::vector<double> fits = logOdds(12.0, true);
  for (int arm = 0; arm < 4; ++arm) {
    auto make = [&]() -> std::unique_ptr<ResponseModel> {
      switch (arm) {
      case 0:
        return std::make_unique<LogisticResponse>(
          y.data(),
          nullptr,
          whole.data(),
          loopN
        );
      case 1:
        return std::make_unique<LogisticResponse>(
          y.data(),
          nullptr,
          fractional.data(),
          loopN
        );
      case 2:
        return std::make_unique<LogisticResponse>(
          y.data(),
          nullptr,
          whole.data(),
          loopN,
          trials.data()
        );
      default:
        return std::make_unique<NBResponse>(counts.data(), nullptr, loopN, 8.0);
      }
    };
    std::vector<double> nbFits = fits;
    std::unique_ptr<ResponseModel> rule = make(), forced = make();
    if (arm == 3)
      for (std::size_t i = 0; i < loopN; ++i)
        nbFits[i] =
          fits[i] - TestPeer::anchor(static_cast<NBResponse&>(*rule), i);
    forced->polyaGammaRows()->setMethod(LatentMethod::rejection);
    ext_rng* a = seeded(41u + arm);
    ext_rng* b = seeded(41u + arm);
    for (int call = 0; call < 3; ++call) {
      rule->refreshLatents(a, nbFits.data(), 1.0);
      forced->refreshLatents(b, nbFits.data(), 1.0);
    }
    check(
      sameBits(rule->latents(), forced->latents(), loopN) && sameStream(a, b) &&
        sameCounts(
          rule->polyaGammaRows()->counts(),
          countsOf(0, 3 * loopN, 0, 0)
        ),
      "pgrows: rows of few mean tries take the rejection draw, the forced "
      "draw's, never a step or a split"
    );
    ext_rng_destroy(a);
    ext_rng_destroy(b);
  }
  printf("ok: pgrows, the rejection draw through the response classes\n");
}

/// Whole rows below the crossover and the rejection draw's log-odds draw as the
/// sum of their units, bitwise, row by row, through LogisticResponse at counts,
/// binomial trials and both, and NBResponse at a fixed shape; fractional
/// rows there take the split, counted, never a step.
void testBelowCrossover() {
  const std::vector<double> y = binaryRows(), counts = cycled({0, 1, 4, 2});
  const std::vector<double> whole = cycled({1, 3, 2}), trials = cycled({1, 4});
  const std::vector<double> fits = logOdds(1.0, true);
  struct Arm {
    const double* weights;
    const double* trials;
  };
  const Arm arms[] = {
    {whole.data(), nullptr},
    {nullptr, trials.data()},
    {whole.data(), trials.data()}
  };
  for (const Arm& arm : arms) {
    LogisticResponse
      response(y.data(), nullptr, arm.weights, loopN, arm.trials);
    ext_rng* a = seeded(51u);
    ext_rng* b = seeded(51u);
    response.refreshLatents(a, fits.data(), 1.0);
    bool same = true;
    for (std::size_t i = 0; i < loopN; ++i) {
      double shape = (arm.weights != nullptr ? arm.weights[i] : 1.0) *
                     (arm.trials != nullptr ? arm.trials[i] : 1.0);
      same = same && sameBits(
                       response.latents()[i],
                       simulatePolyaGammaShape(b, shape, fits[i])
                     );
    }
    check(
      same && sameStream(a, b) &&
        sameCounts(response.polyaGammaRows()->counts(), {}),
      "pgrows: logistic whole rows below the crossover are the sum of "
      "their units, bitwise"
    );
    ext_rng_destroy(a);
    ext_rng_destroy(b);
  }
  {
    NBResponse response(counts.data(), nullptr, loopN, 3.0);
    std::vector<double> nbFits(loopN);
    for (std::size_t i = 0; i < loopN; ++i)
      nbFits[i] = fits[i] - TestPeer::anchor(response, i);
    ext_rng* a = seeded(52u);
    ext_rng* b = seeded(52u);
    response.refreshLatents(a, nbFits.data(), 1.0);
    bool same = true;
    for (std::size_t i = 0; i < loopN; ++i)
      same = same && sameBits(
                       response.latents()[i],
                       simulatePolyaGammaShape(
                         b,
                         counts[i] + 3.0,
                         nbFits[i] + TestPeer::anchor(response, i)
                       )
                     );
    check(
      same && sameStream(a, b) &&
        sameCounts(response.polyaGammaRows()->counts(), {}),
      "pgrows: nbinom whole rows below the crossover are the sum of "
      "their units, bitwise"
    );
    ext_rng_destroy(a);
    ext_rng_destroy(b);
  }
  {
    const std::vector<double> fractional = cycled({0.5, 2.5, 10.25, 63.5});
    LogisticResponse response(y.data(), nullptr, fractional.data(), loopN);
    ext_rng* a = seeded(53u);
    for (int call = 0; call < 2; ++call)
      response.refreshLatents(a, fits.data(), 1.0);
    check(
      sameCounts(
        response.polyaGammaRows()->counts(),
        countsOf(0, 0, 2 * loopN, 0)
      ),
      "pgrows: fractional rows below the crossover take the split"
    );
    ext_rng_destroy(a);
  }
  printf("ok: pgrows, below the crossover through the response classes\n");
}

/// Rows past the crossover through LogisticResponse, at log-odds 0 and, for
/// shapes only the lower floor takes, 3.5: marked at the first refresh, so
/// drawn by the sum and cleared; stepping at the second from their values,
/// bitwise the steps taken by hand.
/// Under a widening no try decides through, the rejection draw's rows are close
/// calls that keep their values and stay marked, and the next refresh
/// without it clears them.
void testMarksThroughTheLoop() {
  const std::vector<double> y = binaryRows();
  auto noneMarked = [](const ResponseModel& response) {
    return std::none_of(
      response.rowMarks().begin(),
      response.rowMarks().end(),
      [](std::uint8_t m) { return m != 0; }
    );
  };
  ext_rng* rng = seeded(61u);
  struct Cell {
    double psi, firstShape, secondShape, nbShape;
  };
  for (const Cell& cell :
       {Cell{0.0, 2000.0, 1200.0, 2000.0}, Cell{3.5, 700.0, 995.0, 800.0}}) {
    const std::vector<double> large =
      cycled({cell.firstShape, cell.secondShape});
    const std::vector<double> psi = logOdds(cell.psi, true);
    LogisticResponse response(y.data(), nullptr, large.data(), loopN);
    response.markEveryRow();
    response.refreshLatents(rng, psi.data(), 1.0);
    const bool sumFirst = sameCounts(response.polyaGammaRows()->counts(), {}) &&
                          noneMarked(response);
    // the second refresh steps each row from its installed value: bitwise the
    // steps taken by hand from the same values and seed
    std::vector<double> stepped(response.latents(), response.latents() + loopN);
    ext_rng_setSeed(rng, 62u);
    ext_rng* hand = seeded(62u);
    response.refreshLatents(rng, psi.data(), 1.0);
    PolyaGammaRows byHand;
    TallyPoll poll;
    for (std::size_t i = 0; i < loopN; ++i)
      byHand.draw(i, large[i], psi[i], false, hand, poll, stepped[i]);
    check(
      sumFirst &&
        sameCounts(
          response.polyaGammaRows()->counts(),
          countsOf(loopN, 0, 0, 0)
        ) &&
        sameBits(response.latents(), stepped.data(), loopN) &&
        sameStream(rng, hand),
      "pgrows: marked rows past the crossover take the sum and are "
      "cleared; unmarked, they step from their values"
    );
    ext_rng_destroy(hand);

    // nbinom passes its marks the same way: its shapes, y + nbShape, are past
    // the crossover, so a marked row takes the sum and an unmarked one steps
    const std::vector<double> counts = cycled({0, 1, 4, 2});
    NBResponse nb(counts.data(), nullptr, loopN, cell.nbShape);
    std::vector<double> nbFits(loopN);
    for (std::size_t i = 0; i < loopN; ++i)
      nbFits[i] = psi[i] - TestPeer::anchor(nb, i);
    nb.markEveryRow();
    nb.refreshLatents(rng, nbFits.data(), 1.0);
    const bool nbSum =
      sameCounts(nb.polyaGammaRows()->counts(), {}) && noneMarked(nb);
    nb.refreshLatents(rng, nbFits.data(), 1.0);
    check(
      nbSum &&
        sameCounts(nb.polyaGammaRows()->counts(), countsOf(loopN, 0, 0, 0)),
      "pgrows: marked nbinom rows past the crossover take the sum and are "
      "cleared; unmarked, they step"
    );
  }

  const std::vector<double> small = cycled({8, 20}), far = logOdds(12.0, true);
  LogisticResponse widened(y.data(), nullptr, small.data(), loopN);
  widened.refreshLatents(rng, far.data(), 1.0);
  std::vector<double> before(widened.latents(), widened.latents() + loopN);
  widened.markEveryRow();
  widened.polyaGammaRows()->setTestSettings(LatentTestSettings{.widen = 1e300});
  widened.refreshLatents(rng, far.data(), 1.0);
  const bool kept = sameBits(widened.latents(), before.data(), loopN) &&
                    std::all_of(
                      widened.rowMarks().begin(),
                      widened.rowMarks().end(),
                      [](std::uint8_t m) { return m != 0; }
                    );
  widened.polyaGammaRows()->setTestSettings(LatentTestSettings{.widen = 0.0});
  widened.refreshLatents(rng, far.data(), 1.0);
  check(
    kept &&
      sameCounts(
        widened.polyaGammaRows()->counts(),
        countsOf(0, 3 * loopN, 0, loopN)
      ) &&
      noneMarked(widened),
    "pgrows: a close call keeps the row's value and its mark, and the "
    "next draw clears it"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, marks through the loop\n");
}

/// nbinom at counts past the crossover, the fits held. Where r is held a refresh
/// steps the rows the last one drew; where it is drawn no row's latent outlives
/// the r it was drawn at: every refresh draws every row, none by the step, and
/// again after a close call; the marks go in at every row, and stay at one out
/// of the likelihood.
void testDrawnShapeDrawsFresh() {
  const std::vector<double> counts = cycled({100, 900, 1250, 2000, 400});
  const std::vector<double> fits(loopN, 0.0);
  ext_rng* rng = seeded(71u);
  NBResponse held(counts.data(), nullptr, loopN, 3.5);
  NBResponse drawn(counts.data(), nullptr, loopN, -1.0);
  held.refreshLatents(rng, fits.data(), 1.0);
  held.refreshLatents(rng, fits.data(), 1.0);
  bool everyRow = true;
  auto refresh = [&] {
    const std::vector<double> before(drawn.latents(), drawn.latents() + loopN);
    drawn.refreshLatents(rng, fits.data(), 1.0);
    for (std::size_t i = 0; i < loopN; ++i)
      everyRow = everyRow && drawn.latents()[i] != before[i];
  };
  // whether the rows marked are those out of the likelihood
  std::vector<double> active(loopN, 1.0);
  auto marksAreRowsOut = [&] {
    for (std::size_t i = 0; i < loopN; ++i)
      if ((drawn.rowMarks()[i] != 0) != (active[i] == 0.0)) return false;
    return true;
  };
  for (int sweep = 0; sweep < 200; ++sweep) refresh();
  check(
    held.polyaGammaRows()->counts().steps > 0 &&
      drawn.polyaGammaRows()->counts().steps == 0 && everyRow,
    "pgrows: a drawn shape draws every row fresh at every refresh"
  );

  drawn.polyaGammaRows()->setTestSettings(LatentTestSettings{.widen = 0.05});
  const std::uint64_t closeBefore = drawn.polyaGammaRows()->counts().closeCalls;
  for (int sweep = 0; sweep < 200; ++sweep) refresh();
  check(
    drawn.polyaGammaRows()->counts().closeCalls > closeBefore + 20 &&
      everyRow && marksAreRowsOut(),
    "pgrows: at a drawn shape a row whose draw was a close call is drawn "
    "again, not left at the last shape's latent"
  );
  drawn.polyaGammaRows()->setTestSettings(LatentTestSettings{});

  active[1] = 0.0;
  drawn.setActiveRows(active.data());
  drawn.refreshLatents(rng, fits.data(), 1.0);
  check(
    marksAreRowsOut(),
    "pgrows: a drawn shape leaves a row out of the likelihood marked"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, a drawn shape draws fresh\n");
}

/// A cancel through LogisticResponse at rows that step: each is charged
/// 1024 units, so the poll falls due on the 64th, which stops before that row
/// settles: 63 steps counted and every later row as it was.
void testCancelOnTheStep() {
  const std::size_t n = 200;
  const std::vector<double> y = binaryRows(n), large = cycled({2000}, n);
  std::vector<double> fits(n, 0.5);
  LogisticResponse response(y.data(), nullptr, large.data(), n);
  ext_rng* rng = seeded(71u);
  response.refreshLatents(rng, fits.data(), 1.0);
  std::vector<double> before(response.latents(), response.latents() + n);
  int calls = 0;
  std::function<bool()> cancel = [&calls]() { return ++calls >= 1; };
  response.setRefreshCancel(&cancel);
  bool canceled = false;
  try {
    response.refreshLatents(rng, fits.data(), 1.0);
  } catch (const RefreshCanceled&) {
    canceled = true;
  }
  response.setRefreshCancel(nullptr);
  check(
    canceled && calls == 1 &&
      sameCounts(response.polyaGammaRows()->counts(), countsOf(63, 0, 0, 0)) &&
      sameBits(response.latents() + 63, before.data() + 63, n - 63),
    "pgrows: a cancel falls on the 64th step and leaves it and every "
    "later row as they were"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, a cancel on the step's charge\n");
}

/// A forced rejection draw's refusal through the loops: logistic keeps the
/// rows drawn before the refused one, cleared, and leaves the rest as they
/// were, still marked; nbinom with a drawn shape puts every omega, the shape
/// and every mark back.
void testRefusalsPutBack() {
  const std::size_t n = 6;
  const std::size_t refusedRow = 3;
  std::vector<double> y(n, 0.0), fits(n, 30.0), weights(n, 1.0);
  y[1] = 1.0;
  fits[refusedRow] = 0.0;
  weights[refusedRow] = 50.0;
  {
    LogisticResponse response(y.data(), nullptr, weights.data(), n);
    ext_rng* rng = seeded(111u);
    std::vector<double> before(response.latents(), response.latents() + n);
    response.polyaGammaRows()->setMethod(LatentMethod::rejection);
    bool refused = false;
    try {
      response.refreshLatents(rng, fits.data(), 1.0);
    } catch (const LatentDrawRefused& e) {
      refused = e.row == refusedRow;
    }
    const std::vector<std::uint8_t>& marks = response.rowMarks();
    bool laterKept = sameBits(
      response.latents() + refusedRow,
      before.data() + refusedRow,
      n - refusedRow
    );
    bool marked = true;
    for (std::size_t i = 0; i < n; ++i)
      marked = marked && (marks[i] != 0) == (i >= refusedRow);
    check(
      refused && laterKept && marked &&
        sameCounts(
          response.polyaGammaRows()->counts(),
          countsOf(0, refusedRow, 0, 0)
        ),
      "pgrows: a refusal in the logistic loop keeps the rows drawn and "
      "leaves the rest marked as they were"
    );
    ext_rng_destroy(rng);
  }
  {
    // The refused refresh must move r for the put-back to show: an unrefused
    // twin on the same stream draws the r the refused refresh drew, since r is
    // drawn ahead of every omega. The counts stand to their means as at an r
    // near 1, where only the row of the small mean meets the refusal.
    std::vector<double> counts(n, 200.0);
    counts[refusedRow] = 20.0;
    const double heldShape = 1.0;
    NBResponse response(counts.data(), nullptr, n, -1.0);
    NBResponse twin(counts.data(), nullptr, n, -1.0);
    fits.assign(n, std::log(1000.0) - response.fitShift());
    fits[refusedRow] = std::log(4.0) - response.fitShift();
    ext_rng* rng = seeded(112u);
    ext_rng* twinRng = seeded(112u);
    response.refreshLatents(rng, fits.data(), 1.0);
    twin.refreshLatents(twinRng, fits.data(), 1.0);
    response.markRow(1);
    response.restoreShape(heldShape);
    twin.restoreShape(heldShape);
    const std::vector<double> before(
      response.latents(),
      response.latents() + n
    );
    const std::vector<std::uint8_t> marksBefore = response.rowMarks();
    twin.refreshLatents(twinRng, fits.data(), 1.0);
    response.polyaGammaRows()->setMethod(LatentMethod::rejection);
    bool refused = false;
    try {
      response.refreshLatents(rng, fits.data(), 1.0);
    } catch (const LatentDrawRefused& e) {
      refused = e.row == refusedRow;
    }
    check(
      twin.shape() != heldShape && refused &&
        sameBits(response.latents(), before.data(), n) &&
        response.shape() == heldShape && response.rowMarks() == marksBefore,
      "pgrows: a refusal in the nbinom loop whose drawn shape moved puts the "
      "omegas, the shape and the marks back"
    );
    ext_rng_destroy(rng);
    ext_rng_destroy(twinRng);
  }
  printf("ok: pgrows, refusals through the loops\n");
}

/// drawFresh(), the draw of a caller with no value to keep: bitwise a marked
/// row's draw at every case of the rule, the step's region included, which it
/// never steps in; after a close call drawn again and counted, so the value a
/// try starts from is never returned; false where the poll stops it.
void testDrawFresh() {
  ext_rng* rng = seeded(221u);
  ext_rng* twin = seeded(221u);
  PolyaGammaRows fresh, rows;
  TallyPoll poll, twinPoll;
  bool same = true;
  for (double b : {0.3, 1.0, 2.0, 2.5, 20.0, 2000.0}) {
    for (double psi : {0.0, 0.5, -2.0, 12.0}) {
      double omega = 0.0, marked = 0.25 * b;
      same =
        same && fresh.drawFresh(0, b, psi, rng, poll, omega) &&
        drawOne(rows, twin, twinPoll, b, psi, true, marked) == RowDraw::drawn &&
        sameBits(omega, marked);
    }
  }
  check(
    same && sameStream(rng, twin) && poll.charged == twinPoll.charged &&
      sameCounts(fresh.counts(), rows.counts()) && fresh.counts().steps == 0,
    "pgrows: drawFresh draws as a marked row is drawn"
  );

  fresh.setTestSettings(LatentTestSettings{.widen = 0.05});
  bool drawn = true;
  for (int i = 0; i < 2000; ++i) {
    double omega = 0.0;
    drawn = drawn && fresh.drawFresh(0, 0.5, 1.0, rng, poll, omega) &&
            omega > 0.0 && omega != 0.125;
  }
  check(
    drawn && fresh.counts().closeCalls > 0 &&
      fresh.counts().rejectionSplits ==
        rows.counts().rejectionSplits + 2000 + fresh.counts().closeCalls,
    "pgrows: drawFresh draws again after a close call and counts it"
  );

  TallyPoll stops;
  stops.stopAt = 3;
  double omega = 0.0;
  check(
    !fresh.drawFresh(0, 2000.0, 0.5, rng, stops, omega) && stops.calls == 3,
    "pgrows: drawFresh stops where its poll does"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(twin);
  printf("ok: pgrows, a fresh draw without a row\n");
}

/// PG(b, psi)'s mean and variance.
void pgMoments(double b, double psi, double& mean, double& variance) {
  if (psi == 0.0) {
    mean = b / 4.0;
    variance = b / 24.0;
    return;
  }
  const double c = std::cosh(0.5 * psi);
  mean = b / (2.0 * psi) * std::tanh(0.5 * psi);
  variance = b * (std::sinh(psi) - psi) / (4.0 * psi * psi * psi * c * c);
}

/// The draws' mean and variance through each response class's own loop at
/// shapes 0.5 (no unit) and 2.5 (two units and the fraction), at psi 0 and
/// 1.5, against PG(b, psi)'s: the mean within 4.5 standard errors, the
/// variance within 6%, 5 of its standard errors at b 0.5 and psi 0. A binomial
/// row reaches the shape as four trials at the weight b / 4, so a rounded
/// weight misses it.
void testLoopMoments() {
  const std::size_t n = 100000;
  const std::vector<double> y = binaryRows(n);
  for (double b : {0.5, 2.5}) {
    for (double psi : {0.0, 1.5}) {
      for (const char* family : {"logistic", "nbinom", "binomial"}) {
        std::vector<double> fits(n, psi);
        std::vector<double> weights(n, b), counts(n, b - 0.5);
        const std::vector<double> trials(n, 4.0), successes(n, 1.0),
          shares(n, b / 4.0);
        std::unique_ptr<ResponseModel> response;
        const std::string name(family);
        if (name == "logistic") {
          response = std::make_unique<LogisticResponse>(
            y.data(),
            nullptr,
            weights.data(),
            n
          );
        } else if (name == "binomial") {
          response = std::make_unique<LogisticResponse>(
            successes.data(),
            nullptr,
            shares.data(),
            n,
            trials.data()
          );
        } else {
          auto nb =
            std::make_unique<NBResponse>(counts.data(), nullptr, n, 0.5);
          for (std::size_t i = 0; i < n; ++i)
            fits[i] = psi - TestPeer::anchor(*nb, i);
          response = std::move(nb);
        }
        ext_rng* rng = seeded(name == "nbinom" ? 82u : 81u);
        response->refreshLatents(rng, fits.data(), 1.0);
        double sum = 0.0, sumSq = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
          sum += response->latents()[i];
          sumSq += response->latents()[i] * response->latents()[i];
        }
        const double mean = sum / n;
        const double variance = (sumSq - n * mean * mean) / (n - 1);
        double expectedMean, expectedVariance;
        pgMoments(b, psi, expectedMean, expectedVariance);
        const double z =
          (mean - expectedMean) / std::sqrt(expectedVariance / n);
        char what[160];
        std::snprintf(
          what,
          sizeof what,
          "pgrows: %s at b %g, psi %g: mean z %.2f, variance "
          "ratio %.4f",
          family,
          b,
          psi,
          z,
          variance / expectedVariance
        );
        printf("%s\n", what);
        check(
          std::fabs(z) < 4.5 &&
            std::fabs(variance / expectedVariance - 1.0) < 0.06,
          what
        );
        ext_rng_destroy(rng);
      }
    }
  }
  printf("ok: pgrows, the loops' moments\n");
}

/// The step's floors from both sides, 1,000 and, past a log-odds of 3, 700: a
/// row one unit below its floor, marked or not, and a marked row at it are the
/// sum of their units, an unmarked row at it steps, and each one's draws have
/// PG(b, psi)'s mean and variance.
void testStepEdgeMoments() {
  constexpr int n = 10000;
  const double past = std::nextafter(3.0, 4.0);
  struct Cell {
    double b, psi;
    bool stepsUnmarked;
  };
  std::uint32_t seed = 1300u;
  for (const Cell& cell :
       {Cell{999.0, 0.0, false},
        Cell{1000.0, 0.0, true},
        Cell{999.0, 3.0, false},
        Cell{1000.0, 3.0, true},
        Cell{699.0, past, false},
        Cell{700.0, past, true},
        Cell{999.0, -4.4, true}})
    for (bool marked : {false, true}) {
      const double b = cell.b, psi = cell.psi;
      ext_rng* rng = seeded(seed++);
      PolyaGammaRows rows;
      TallyPoll poll;
      double mean, variance;
      pgMoments(b, psi, mean, variance);
      double omega = mean, sum = 0.0, sumSq = 0.0;
      for (int i = 0; i < n; ++i) {
        drawOne(rows, rng, poll, b, psi, marked, omega);
        sum += omega - mean;
        sumSq += (omega - mean) * (omega - mean);
      }
      ext_rng_destroy(rng);
      const bool steps = !marked && cell.stepsUnmarked;
      const double z = sum / std::sqrt(n * variance);
      const double ratio = sumSq / (n * variance);
      const double ratioSd = std::sqrt(2.0 / n);
      printf(
        "pgrows: %s at b %g, psi %g: mean z %.2f, variance ratio %.3f\n",
        steps ? "steps" : "units",
        b,
        psi,
        z,
        ratio
      );
      check(
        sameCounts(rows.counts(), countsOf(steps ? n : 0, 0, 0, 0)),
        "pgrows: the step starts at its floor, at unmarked rows only"
      );
      check(
        std::fabs(z) < 4.5 && std::fabs(ratio - 1.0) < 4.5 * ratioSd,
        "pgrows: the draws on both sides of the step's floor have PG(b, "
        "psi)'s mean and variance"
      );
    }
  printf("ok: pgrows, the draws about the step's floors\n");
}

/// A row whose log-odds cross the one the step's floor turns on, as a fit
/// moves them: 850 trials, 810 of them successes, psi ~ N(3, 1), psi drawn
/// given omega and omega by the rule in turn, so omega is stepped where psi is
/// past 3 and drawn afresh where it is not. psi's mean, variance and chance of
/// being past 3 are its posterior's, by quadrature, and omega's mean is PG(850,
/// psi)'s on either side of 3, each within 4.5 standard errors by batches. The
/// step is lazy, so an omega that is no draw given its psi would stay to show.
void testLogOddsCrossingTheFloor() {
  const double b = 850.0, kappa = 810.0 - 0.5 * b, priorMean = 3.0;
  double total = 0.0, meanPsi = 0.0, squarePsi = 0.0, pastEdge = 0.0;
  const double width = 0x1p-12;
  for (double psi = 1.0 + 0.5 * width; psi < 5.0; psi += width) {
    const double density = std::exp(
      810.0 * (psi - 3.0) -
      b * (std::log1p(std::exp(psi)) - std::log1p(std::exp(3.0))) -
      0.5 * (psi - priorMean) * (psi - priorMean)
    );
    total += density;
    meanPsi += density * psi;
    squarePsi += density * psi * psi;
    if (psi > 3.0)
      pastEdge += density;
  }
  meanPsi /= total;
  const double variancePsi = squarePsi / total - meanPsi * meanPsi;
  pastEdge /= total;

  constexpr int numBatches = 200, batch = 400, numChecks = 5;
  const char* names[numChecks] = {
    "psi's mean",
    "psi's variance",
    "the chance of a psi past 3",
    "omega's mean where it stepped",
    "omega's mean where it was drawn afresh"
  };
  ext_rng* rng = seeded(1330u);
  PolyaGammaRows rows;
  rows.setTestSettings(LatentTestSettings{.stepKeep = 0.5});
  TallyPoll poll;
  double psi = 3.0, omega = 0.0;
  drawOne(rows, rng, poll, b, psi, true, omega);
  double sums[numChecks] = {}, squares[numChecks] = {};
  std::uint64_t numPast = 0;
  int numCrossings = 0;
  for (int k = 0; k < numBatches; ++k) {
    double sum[numChecks] = {};
    for (int i = 0; i < batch; ++i) {
      const bool wasPast = psi > 3.0;
      const double precision = omega + 1.0;
      psi = (kappa + priorMean) / precision +
            ext_rng_simulateStandardNormal(rng) / std::sqrt(precision);
      const bool isPast = psi > 3.0;
      numCrossings += isPast != wasPast;
      numPast += isPast;
      drawOne(rows, rng, poll, b, psi, false, omega);
      double mean, variance;
      pgMoments(b, psi, mean, variance);
      sum[0] += psi - meanPsi;
      sum[1] += (psi - meanPsi) * (psi - meanPsi) - variancePsi;
      sum[2] += (isPast ? 1.0 : 0.0) - pastEdge;
      sum[isPast ? 3 : 4] += omega - mean;
    }
    for (int j = 0; j < numChecks; ++j) {
      sums[j] += sum[j] / batch;
      squares[j] += sum[j] / batch * (sum[j] / batch);
    }
  }
  ext_rng_destroy(rng);
  check(
    numCrossings > 10000 &&
      sameCounts(rows.counts(), countsOf(numPast, 0, 0, 0)),
    "pgrows: a row steps in the sweeps that find its log-odds past 3, and in "
    "no other"
  );
  for (int j = 0; j < numChecks; ++j) {
    const double mean = sums[j] / numBatches;
    const double z =
      mean /
      std::sqrt((squares[j] / numBatches - mean * mean) / (numBatches - 1.0));
    char what[120];
    std::snprintf(
      what,
      sizeof what,
      "pgrows: log-odds crossing the floor's edge: %s, z %.2f",
      names[j],
      z
    );
    printf("%s\n", what);
    check(std::fabs(z) < 4.5, what);
  }
  printf("ok: pgrows, log-odds that cross the floor's edge\n");
}

/// The lazy step of the test settings: at stepKeep 1 a step keeps the row's
/// value, counted and charged once, after one uniform; at 0.5 three steps
/// from an exact draw leave PG(b, psi)'s mean, the step's own value kept on
/// about half of them and the proposal accepted on nearly all the rest.
void testLazyStep() {
  PolyaGammaRows rows;
  TallyPoll poll;
  ext_rng* rng = seeded(97u);
  ext_rng* hand = seeded(97u);
  rows.setTestSettings(LatentTestSettings{.stepKeep = 1.0});
  double omega = 0.75;
  const RowDraw kept = drawOne(rows, rng, poll, 2e3, 0.5, false, omega);
  ext_rng_simulateContinuousUniform(hand);
  check(
    kept == RowDraw::drawn && omega == 0.75 &&
      sameCounts(rows.counts(), countsOf(1, 0, 0, 0)) && poll.charged == 1 &&
      poll.calls == 1 && sameStream(rng, hand),
    "pgrows: a lazy step that keeps its row draws one uniform, counts a step "
    "and charges one unit"
  );

  const double b = 1200.0, psi = 1.0;
  const std::size_t n = 4000;
  rows.setTestSettings(LatentTestSettings{.stepKeep = 0.5});
  double sum = 0.0;
  long unchanged = 0;
  for (std::size_t i = 0; i < n; ++i) {
    drawOne(rows, rng, poll, b, psi, true, omega);
    for (int s = 0; s < 3; ++s) {
      const double before = omega;
      drawOne(rows, rng, poll, b, psi, false, omega);
      unchanged += omega == before;
    }
    sum += omega;
  }
  double expectedMean, expectedVariance;
  pgMoments(b, psi, expectedMean, expectedVariance);
  const double z = (sum / n - expectedMean) / std::sqrt(expectedVariance / n);
  const double keptFraction = static_cast<double>(unchanged) / (3.0 * n);
  char what[160];
  std::snprintf(
    what,
    sizeof what,
    "pgrows: lazy steps at b %g, psi %g: mean z %.2f, kept on %.3f of steps",
    b,
    psi,
    z,
    keptFraction
  );
  printf("%s\n", what);
  check(std::fabs(z) < 4.5 && keptFraction > 0.45 && keptFraction < 0.6, what);
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
  printf("ok: pgrows, the lazy step\n");
}

// ---- samplers --------------------------------------------------------------

constexpr std::size_t samplerN = 40;

/// Two predictors of 4 and 5 levels, each of their 20 cells holding two
/// rows, and a response of one 0 and one 1 in every cell, so no tree can
/// separate the classes and a fit at heavy counts stays near log-odds 0,
/// inside the step's region.
struct BalancedData {
  std::vector<double> x, y;
  BalancedData() : x(samplerN * 2), y(samplerN) {
    for (std::size_t i = 0; i < samplerN; ++i) {
      x[i] = static_cast<double>(i % 4) / 4.0;
      x[samplerN + i] = static_cast<double>(i % 5) / 5.0;
      y[i] = static_cast<double>(i / 20);
    }
  }
};

/// Each sweep's steps on each chain, read at the next sweep's hook and after
/// the run.
struct SweepSteps {
  std::uint64_t last = 0;
  std::vector<std::uint64_t> steps;
  std::vector<bool> moved; // whether the hook before that sweep moved
};

/// The collapsed scale move, on a logistic fit whose rows all step: on a
/// sweep it takes every row is marked and drawn by the sum, so each sweep
/// steps every row or none, and some sweeps none.
void testCollapsedMoveDrawsFresh() {
  const BalancedData data;
  const std::vector<double> counts = cycled({2000}, samplerN);
  SamplerOptions options;
  options.numTrees = 5;
  options.nodeScale = 3.0;
  options.updateK = true;
  options.kHyperprior.degreesOfFreedom = 1.5;
  options.kHyperprior.scale = 2.0;
  options.rescaleTrees = true;
  ext_rng* rng = seeded(91u);
  ConstantLeafSampler sampler(
    data.x.data(),
    data.y.data(),
    samplerN,
    2,
    counts.data(),
    nullptr,
    ResponseFamily::logistic,
    1.0,
    3.0,
    1.0,
    options,
    &rng
  );
  Results results;
  sampler.run(1, 0, results);
  SweepSteps seen;
  seen.last = sampler.chain(0).latentStepCounts().steps;
  auto body = [&](ChainView&, std::size_t c, std::size_t sweep, bool) {
    std::uint64_t now = sampler.chain(c).latentStepCounts().steps;
    if (sweep > 0)
      seen.steps.push_back(now - seen.last);
    seen.last = now;
    return false;
  };
  SweepHook hook = sweepHookOf(body);
  sampler.run(10, 30, results, {}, hook);
  seen.steps.push_back(sampler.chain(0).latentStepCounts().steps - seen.last);
  const long n = static_cast<long>(samplerN);
  const std::size_t none = static_cast<std::size_t>(
    std::count(seen.steps.begin(), seen.steps.end(), 0L)
  );
  const std::size_t every = static_cast<std::size_t>(
    std::count(seen.steps.begin(), seen.steps.end(), n)
  );
  printf(
    "pgrows: the collapsed move: %zu sweeps, %zu with no step, %zu with "
    "every row stepping\n",
    seen.steps.size(),
    none,
    every
  );
  check(
    seen.steps.size() == 40 && none + every == 40 && none > 0 && every > 0,
    "pgrows: a sweep the collapsed move takes draws every row fresh, "
    "and every other steps every row"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, the collapsed move's sweeps\n");
}

/// A forced rejection draw refused on sweeps the collapsed move may take:
/// each run stops at the sweep's first refresh, with k, the fits and the
/// latents as they were, the move put back on the sweeps it took.
void testCollapsedMoveRefused() {
  const BalancedData data;
  const std::vector<double> counts = cycled({50}, samplerN);
  SamplerOptions options;
  options.numTrees = 5;
  options.nodeScale = 3.0;
  options.updateK = true;
  options.kHyperprior.degreesOfFreedom = 1.5;
  options.kHyperprior.scale = 2.0;
  options.rescaleTrees = true;
  ext_rng* rng = seeded(121u);
  ConstantLeafSampler sampler(
    data.x.data(),
    data.y.data(),
    samplerN,
    2,
    counts.data(),
    nullptr,
    ResponseFamily::logistic,
    1.0,
    3.0,
    1.0,
    options,
    &rng
  );
  Results results;
  sampler.run(1, 0, results);
  sampler.setLatentMethod(LatentMethod::rejection);
  auto& chain = sampler.chain(0);
  bool refusedEvery = true, keptEvery = true;
  for (int attempt = 0; attempt < 16; ++attempt) {
    const double k = TestPeer::forestK(chain);
    const std::vector<double> totals = TestPeer::totalFitsInForest(chain, 0);
    const std::vector<double> latents(
      sampler.latents(0),
      sampler.latents(0) + samplerN
    );
    bool refused = false;
    try {
      sampler.run(1, 0, results);
    } catch (const LatentDrawRefused&) {
      refused = true;
    }
    refusedEvery = refusedEvery && refused;
    keptEvery = keptEvery && TestPeer::forestK(chain) == k &&
                TestPeer::totalFitsInForest(chain, 0) == totals &&
                sameBits(sampler.latents(0), latents.data(), samplerN);
  }
  check(
    refusedEvery && keptEvery,
    "pgrows: a refusal on a sweep the collapsed move takes puts the move "
    "back"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, a refusal under the collapsed move\n");
}

/// Two chains on two threads, the level move made by chain 0 alone in the
/// sweep hook: the move marks every row of chain 0, so the sweep after a
/// move steps no row there, while chain 1 steps every row every sweep.
void testLevelMoveOnTwoThreads() {
  const BalancedData data;
  const std::vector<double> counts = cycled({2000}, samplerN);
  const std::size_t numChains = 2;
  SamplerOptions options;
  options.numTrees = 5;
  options.numChains = numChains;
  options.numThreads = 2;
  options.rescaleTrees =false;
  std::vector<ext_rng*> rngs(numChains);
  for (std::size_t c = 0; c < numChains; ++c)
    rngs[c] = seeded(101u + static_cast<std::uint32_t>(c));
  ConstantLeafSampler sampler(
    data.x.data(),
    data.y.data(),
    samplerN,
    2,
    counts.data(),
    nullptr,
    ResponseFamily::logistic,
    1.0,
    3.0,
    1.0,
    options,
    rngs.data()
  );
  Results results;
  sampler.run(1, 0, results);
  // per chain, written by that chain's thread alone
  std::vector<SweepSteps> seen(numChains);
  std::vector<std::vector<double>> buffers(
    numChains,
    std::vector<double>(samplerN)
  );
  // whole bytes, as two flags of a vector<bool> can share one
  std::vector<std::uint8_t> movedLast(numChains, 0);
  for (std::size_t c = 0; c < numChains; ++c)
    seen[c].last = sampler.chain(c).latentStepCounts().steps;
  auto body = [&](ChainView& view, std::size_t c, std::size_t sweep, bool) {
    SweepSteps& s = seen[c];
    std::uint64_t now = sampler.chain(c).latentStepCounts().steps;
    if (sweep > 0) {
      s.steps.push_back(now - s.last);
      s.moved.push_back(movedLast[c] != 0);
    }
    s.last = now;
    bool moved = false;
    if (c == 0) {
      double S = 0.0;
      moved = view.drawSharedLevelShift(1.0, 0.0, buffers[c].data(), &S) ==
                LevelShiftOutcome::done &&
              S != 0.0;
    }
    movedLast[c] = moved;
    return false;
  };
  SweepHook hook = sweepHookOf(body);
  sampler.run(4, 6, results, {}, hook);
  const long n = static_cast<long>(samplerN);
  bool chain0 = true, chain1 = true;
  std::size_t moves = 0;
  for (std::size_t c = 0; c < numChains; ++c) {
    SweepSteps& s = seen[c];
    s.steps.push_back(sampler.chain(c).latentStepCounts().steps - s.last);
    s.moved.push_back(movedLast[c] != 0);
    for (std::size_t k = 0; k < s.steps.size(); ++k) {
      if (c == 0) {
        chain0 = chain0 && s.steps[k] == (s.moved[k] ? 0 : n);
        moves += s.moved[k] ? 1 : 0;
      } else {
        chain1 = chain1 && s.steps[k] == n && !s.moved[k];
      }
    }
  }
  check(
    seen[0].steps.size() == 10 && seen[1].steps.size() == 10 && moves > 0 &&
      chain0 && chain1,
    "pgrows: on two threads the chain the level move marked steps no "
    "row after a move while the other steps every row"
  );
  for (ext_rng* rng : rngs)
    ext_rng_destroy(rng);
  printf("ok: pgrows, the level move on two threads (%zu moves)\n", moves);
}

/// setData through each response class, at new weights: at an unchanged row
/// count each row keeps its latent, the working response rebuilt from it
/// under the new weights and the served precisions recomposed (a row of
/// count 0 out at 0); at another count every row starts at its PG(b, 0)
/// mean, b/4, a row of count 0 at its shape as if the count were 1. Every
/// row is marked either way. Logistic at fractional weights, nbinom at a
/// fixed shape with rows of count 0.
void testSetDataKeepsLatents() {
  const std::vector<double> y = binaryRows(),
                            weights = cycled({0.375, 2.5, 1.25, 0.75}),
                            moved = cycled({0.625, 1.5, 3.25, 0.25});
  const std::vector<double> fits = logOdds(0.5, true);
  ext_rng* rng = seeded(171u);
  LogisticResponse logistic(y.data(), nullptr, weights.data(), loopN);
  logistic.refreshLatents(rng, fits.data(), 1.0);
  logistic.refreshLatents(rng, fits.data(), 1.0);
  const std::vector<double> drawn(
    logistic.latents(),
    logistic.latents() + loopN
  );
  logistic.setData(y.data(), nullptr, moved.data(), nullptr, nullptr, loopN,
                   nullptr);
  bool rebuilt = true;
  for (std::size_t i = 0; i < loopN; ++i)
    rebuilt = rebuilt && sameBits(
                           logistic.workingResponse()[i],
                           moved[i] * (y[i] - 0.5) / drawn[i] - 0.0
                         );
  const bool kept = sameBits(logistic.latents(), drawn.data(), loopN) &&
                    rebuilt &&
                    std::all_of(
                      logistic.rowMarks().begin(),
                      logistic.rowMarks().end(),
                      [](std::uint8_t m) { return m != 0; }
                    );
  const std::size_t fewer = loopN - 2;
  logistic.refreshLatents(rng, fits.data(), 1.0);
  logistic.setData(y.data(), nullptr, moved.data(), nullptr, nullptr, fewer,
                   nullptr);
  bool cold = logistic.rowMarks().size() == fewer;
  for (std::size_t i = 0; i < fewer; ++i)
    cold = cold && sameBits(logistic.latents()[i], 0.25 * moved[i]);
  check(
    kept && cold,
    "pgrows: logistic setData keeps each row's latent at an unchanged row "
    "count, the working response rebuilt, and cold-starts at another"
  );

  const std::vector<double> counts = cycled({0, 1, 4, 2, 7}),
                            nbWeights = cycled({1, 0, 2}),
                            nbMoved = cycled({2, 1, 0});
  const double r = 4.0;
  NBResponse nb(counts.data(), nullptr, loopN, r, nbWeights.data());
  // the working response and the served precisions at nbMoved from omega
  auto stated = [&](const double* omega, std::size_t n) {
    bool equal = true;
    for (std::size_t i = 0; i < n; ++i) {
      const double half = 0.5 * (counts[i] - r),
                   kappa = nbMoved[i] != 0.0 ? nbMoved[i] * half : half;
      equal = equal &&
              sameBits(
                nb.workingResponse()[i],
                kappa / omega[i] - TestPeer::anchor(nb, i)
              ) &&
              sameBits(
                nb.workingWeights()[i],
                nbMoved[i] == 0.0 ? 0.0 : omega[i]
              );
    }
    return equal;
  };
  std::vector<double> nbFits(loopN);
  for (std::size_t i = 0; i < loopN; ++i)
    nbFits[i] = fits[i] - TestPeer::anchor(nb, i);
  nb.refreshLatents(rng, nbFits.data(), 1.0);
  const std::vector<double> nbDrawn(nb.latents(), nb.latents() + loopN);
  nb.setData(counts.data(), nullptr, nbMoved.data(), nullptr, nullptr, loopN,
             nullptr);
  const bool nbKept = sameBits(nb.latents(), nbDrawn.data(), loopN) &&
                      stated(nbDrawn.data(), loopN);
  nb.setData(counts.data(), nullptr, nbMoved.data(), nullptr, nullptr, fewer,
             nullptr);
  std::vector<double> nbCold(fewer);
  for (std::size_t i = 0; i < fewer; ++i)
    nbCold[i] =
      0.25 * (nbMoved[i] > 0.0 ? (counts[i] + r) * nbMoved[i] : counts[i] + r);
  check(
    nbKept && sameBits(nb.latents(), nbCold.data(), fewer) &&
      stated(nbCold.data(), fewer),
    "pgrows: nbinom setData keeps each row's latent at an unchanged row "
    "count and cold-starts at another, the working response rebuilt and "
    "the served precisions recomposed from either"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, setData's latents\n");
}

/// A one-chain logistic sampler on \p data at \p weights, its generator
/// seeded at \p seed.
std::unique_ptr<ConstantLeafSampler>
balancedLogistic(const BalancedData& data, const std::vector<double>& weights,
                 ext_rng*& rng, std::uint32_t seed) {
  SamplerOptions options;
  options.numTrees = 5;
  rng = seeded(seed);
  return std::make_unique<ConstantLeafSampler>(
    data.x.data(),
    data.y.data(),
    samplerN,
    2,
    weights.data(),
    nullptr,
    ResponseFamily::logistic,
    1.0,
    3.0,
    1.0,
    options,
    &rng
  );
}

/// The latents setData keeps are a starting value only: setData marks every
/// row, so a sampler whose latents were set to cold values before setData
/// draws bitwise as its twin that kept them, at whole weights under the rule
/// and at fractional weights with the step forced, where every later sweep
/// steps from the value the first one drew (freshLatentsAfterChange off).
void testSetDataStartIsNotRead() {
  const BalancedData data;
  struct Case {
    const char* name;
    std::vector<double> weights;
    bool forceStep;
  };
  const std::vector<Case> cases = {
    {"whole weights", cycled({1, 2, 3}, samplerN), false},
    {"fractional weights", cycled({0.375, 2.5, 1.25}, samplerN), true},
  };
  for (const Case& c : cases) {
    ext_rng *rngA = nullptr, *rngB = nullptr;
    auto a = balancedLogistic(data, c.weights, rngA, 181u);
    auto b = balancedLogistic(data, c.weights, rngB, 181u);
    if (c.forceStep) {
      a->setLatentMethod(LatentMethod::step);
      b->setLatentMethod(LatentMethod::step);
    }
    // the marks rule, under which the rows a change did not reach step
    a->setFreshLatentsAfterChange(false);
    b->setFreshLatentsAfterChange(false);
    Results results;
    a->run(3, 0, results);
    b->run(3, 0, results);
    // both take the same state back, b's latents set to the cold start
    SamplerStateData stateA, stateB;
    a->getState(stateA);
    b->getState(stateB);
    for (std::size_t i = 0; i < samplerN; ++i)
      stateB.chains[0].latents[i] = 0.25 * std::max(c.weights[i], 1.0);
    check(a->setState(stateA, nullptr) && b->setState(stateB, nullptr),
          "pgrows: the twins' states in");
    const std::uint64_t stepsBefore = a->chain(0).latentStepCounts().steps;
    check(
      a->setData(data.x.data(), data.y.data(), samplerN, c.weights.data(),
                 nullptr, nullptr, 0) &&
        b->setData(data.x.data(), data.y.data(), samplerN, c.weights.data(),
                   nullptr, nullptr, 0),
      "pgrows: the twins' data in"
    );
    const bool startsDiffer =
      !sameBits(a->latents(0), b->latents(0), samplerN);
    a->run(4, 0, results);
    b->run(4, 0, results);
    const bool stepped =
      !c.forceStep || a->chain(0).latentStepCounts().steps > stepsBefore;
    char label[200];
    std::snprintf(
      label,
      sizeof label,
      "pgrows: after setData a sampler started from cold latents draws "
      "bitwise as its twin that kept them, at %s",
      c.name
    );
    check(
      startsDiffer && stepped &&
        sameBits(a->latents(0), b->latents(0), samplerN) &&
        TestPeer::treeFits(a->chain(0)) == TestPeer::treeFits(b->chain(0)),
      label
    );
    ext_rng_destroy(rngA);
    ext_rng_destroy(rngB);
  }
  printf("ok: pgrows, setData's start is not read\n");
}

/// A large shape drop with the step forced, freshLatentsAfterChange off so
/// that the other rows step: rows 0 and 20, one cell's 0 and
/// 1, at weight 40,000.5 step near log-odds 0, their latents near 1e4; row 0
/// set to weight 0.5 by setWeights is marked, so the next sweep draws it
/// fresh by the split, its latent then below 10, with no close call, where
/// a step from 1e4 at shape 0.5 would leave it there.
void testLargeShapeDrop() {
  const BalancedData data;
  std::vector<double> weights(samplerN, 1.0);
  weights[0] = weights[20] = 40000.5;
  ext_rng* rng = nullptr;
  auto sampler = balancedLogistic(data, weights, rng, 191u);
  sampler->setLatentMethod(LatentMethod::step);
  sampler->setFreshLatentsAfterChange(false);
  Results results;
  sampler->run(4, 0, results);
  const LatentStepCounts before = sampler->chain(0).latentStepCounts();
  const double large = sampler->latents(0)[0];
  weights[0] = 0.5;
  sampler->setWeights(weights.data());
  sampler->run(1, 0, results);
  const LatentStepCounts after = sampler->chain(0).latentStepCounts();
  const double dropped = sampler->latents(0)[0];
  sampler->run(3, 0, results);
  const LatentStepCounts later = sampler->chain(0).latentStepCounts();
  printf(
    "pgrows: the large shape drop: row 0's latent %.4g before, %.4g after\n",
    large,
    dropped
  );
  check(
    before.steps > 0 && large > 1e3 && dropped < 10.0 &&
      after.rejectionSplits - before.rejectionSplits == 1 &&
      after.steps - before.steps == static_cast<std::uint64_t>(samplerN) - 1 &&
      later.closeCalls == 0 && sampler->latents(0)[0] < 10.0,
    "pgrows: a fractional row whose shape drops from 40,000.5 to 0.5 is "
    "drawn fresh at the next sweep, with no close call"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, the large shape drop\n");
}

/// The steps of each of \p sweeps one-sweep runs of \p sampler.
std::vector<std::uint64_t> stepsPerSweep(ConstantLeafSampler& sampler,
                                        std::size_t sweeps) {
  std::vector<std::uint64_t> steps;
  Results results;
  for (std::size_t s = 0; s < sweeps; ++s) {
    const std::uint64_t before = sampler.chain(0).latentStepCounts().steps;
    sampler.run(1, 0, results);
    steps.push_back(sampler.chain(0).latentStepCounts().steps - before);
  }
  return steps;
}

/// SamplerOptions::freshLatentsAfterChange, on a fit whose 40 rows at count
/// 2,000 all step under the rule. A fit nothing changes between sweeps steps
/// every row at every sweep after its first, a setter called before that
/// sweep included. From one row's weight changed between sweeps on, no row
/// steps at any sweep; off, every row steps again, and on again no row does,
/// with no new change. Off from creation, the sweep after a change steps the
/// rows it did not reach. A change inside a sweep hook and a state install
/// count as a change, and so do one made while off and one whose marks
/// growFromRoot's own draw clears. At a drawn negative-binomial shape no row
/// steps at any sweep, with no change.
void testFreshAfterChange() {
  const BalancedData data;
  std::vector<double> counts = cycled({2000}, samplerN);
  const std::vector<double> zeros(samplerN, 0.0);
  const std::uint64_t n = static_cast<std::uint64_t>(samplerN);
  const std::vector<std::uint64_t> every(3, n), none(3, 0);
  ext_rng* rng = nullptr;

  auto sampler = balancedLogistic(data, counts, rng, 201u);
  sampler->setOffset(zeros.data(), false);
  const bool first = stepsPerSweep(*sampler, 1)[0] == 0;
  check(first && stepsPerSweep(*sampler, 3) == every,
        "pgrows: a fit changed only before its first sweep steps every row "
        "at every later sweep");
  counts[5] = 1001.0;
  sampler->setWeights(counts.data());
  check(stepsPerSweep(*sampler, 3) == none,
        "pgrows: from a change between sweeps on, every row is drawn fresh "
        "at every sweep");
  sampler->setFreshLatentsAfterChange(false);
  const bool offSteps = stepsPerSweep(*sampler, 3) == every;
  sampler->setFreshLatentsAfterChange(true);
  check(offSteps && stepsPerSweep(*sampler, 3) == none,
        "pgrows: turned off, every row steps; on again, none does with no "
        "new change");
  ext_rng_destroy(rng);

  auto off = balancedLogistic(data, counts, rng, 202u);
  off->setFreshLatentsAfterChange(false);
  stepsPerSweep(*off, 2);
  counts[5] = 2000.0;
  off->setWeights(counts.data());
  check(stepsPerSweep(*off, 2) == std::vector<std::uint64_t>{n - 1, n},
        "pgrows: off, the sweep after a change draws the row it reached "
        "fresh and steps the rest");
  off->setFreshLatentsAfterChange(true);
  check(stepsPerSweep(*off, 2) == std::vector<std::uint64_t>(2, 0),
        "pgrows: a change made while off counts once the setting is on");
  ext_rng_destroy(rng);

  auto grown = balancedLogistic(data, counts, rng, 206u);
  stepsPerSweep(*grown, 2);
  counts[5] = 1001.0;
  grown->setWeights(counts.data());
  grown->growFromRoot(1);
  check(stepsPerSweep(*grown, 3) == none,
        "pgrows: a change whose marks growFromRoot's draw clears still counts");
  ext_rng_destroy(rng);

  for (const bool inHook : {true, false}) {
    auto changed = balancedLogistic(data, counts, rng, inHook ? 203u : 204u);
    stepsPerSweep(*changed, 2);
    Results results;
    if (inHook) {
      auto body = [&](ChainView& view, std::size_t, std::size_t sweep, bool) {
        if (sweep == 0) view.setOffsetHoldingScale(zeros.data());
        return false;
      };
      SweepHook hook = sweepHookOf(body);
      changed->run(3, 0, results, {}, hook);
    } else {
      SamplerStateData state;
      changed->getState(state);
      check(changed->setState(state, nullptr), "pgrows: the state in");
    }
    check(stepsPerSweep(*changed, 3) == none,
          inHook ? "pgrows: a change inside a sweep hook is a change"
                 : "pgrows: a state install between sweeps is a change");
    ext_rng_destroy(rng);
  }

  const std::vector<double> nbCounts =
    cycled({100, 900, 250, 2000, 400}, samplerN);
  SamplerOptions options;
  options.numTrees = 5;
  options.shape = -1.0;
  rng = seeded(205u);
  ConstantLeafSampler nb(data.x.data(), nbCounts.data(), samplerN, 2, nullptr,
                         nullptr, ResponseFamily::nbinom, 1.0, 3.0, 1.0,
                         options, &rng);
  check(stepsPerSweep(nb, 3) == none,
        "pgrows: at a drawn negative-binomial shape no row steps");
  ext_rng_destroy(rng);
  printf("ok: pgrows, fresh latents after a change\n");
}

/// A sampler built from a state goes on as the stored one: \p original,
/// changed between sweeps or not, against a new sampler holding its state,
/// over sweeps at counts of 2,000, and at mixed counts where only the last row,
/// or every row but the first, is past the step's floor. Each sweep steps the
/// same number of rows and the fits agree but for rounding, at either setting,
/// a row marked when the state was read drawn fresh in both. A state whose
/// trees the install has to move counts as a change, and so does a change to
/// the new sampler before its first sweep, but not where the stored one had not
/// swept.
void testStoredHistory() {
  const BalancedData data;
  const std::vector<double> counts = cycled({2000}, samplerN);
  std::vector<double> moved = counts;
  moved[5] = 1001.0;
  const std::uint64_t n = static_cast<std::uint64_t>(samplerN);
  const std::vector<std::uint64_t> every(3, n), none(3, 0);
  const std::vector<std::uint64_t> allButOne = {n - 1, n, n};
  ext_rng *rng = nullptr, *newRng = nullptr;
  Results results;

  struct Case {
    const char* name;
    bool change, fresh;
    const std::vector<std::uint64_t>& steps;
  };
  const Case cases[] = {
    {"unchanged", false, true, every},
    {"changed", true, true, none},
    {"unchanged, the setting off", false, false, every},
    {"changed, the setting off", true, false, allButOne}};
  for (const Case& c : cases) {
    auto original = balancedLogistic(data, counts, rng, 221u);
    original->setFreshLatentsAfterChange(c.fresh);
    original->run(3, 0, results);
    const std::vector<double>& weights = c.change ? moved : counts;
    if (c.change) original->setWeights(weights.data());
    SamplerStateData state;
    original->getState(state);
    auto copy = balancedLogistic(data, weights, newRng, 222u);
    copy->setFreshLatentsAfterChange(c.fresh);
    check(copy->setState(state, nullptr), "pgrows: the state in");
    bool agree = true;
    std::vector<std::uint64_t> steps, copySteps;
    for (int sweep = 0; sweep < 3; ++sweep) {
      steps.push_back(stepsPerSweep(*original, 1)[0]);
      copySteps.push_back(stepsPerSweep(*copy, 1)[0]);
      const auto& fits = TestPeer::totalFitsInForest(original->chain(0), 0);
      const auto& copyFits = TestPeer::totalFitsInForest(copy->chain(0), 0);
      for (std::size_t i = 0; i < samplerN; ++i)
        agree = agree && std::fabs(fits[i] - copyFits[i]) < 1e-9;
    }
    const std::string name(c.name);
    check(steps == c.steps && copySteps == c.steps,
          ("pgrows: " + name + ", a new sampler holding the state steps the "
           "rows the stored one steps").c_str());
    check(agree, ("pgrows: " + name + ", its fits are the stored one's but "
                  "for rounding").c_str());
    ext_rng_destroy(rng);
    ext_rng_destroy(newRng);
  }

  // mixed shapes, only the last row past the step's floor or every row but the
  // first, the setting off: the moved row is past the floor, the state lists
  // it, and a new sampler holding the state steps what the stored one steps
  for (const bool lastOnly : {true, false}) {
    std::vector<double> mixed(samplerN, lastOnly ? 1.0 : 2000.0);
    mixed[lastOnly ? samplerN - 1 : 0] = lastOnly ? 2000.0 : 1.0;
    const std::size_t row = lastOnly ? samplerN - 1 : 5;
    std::vector<double> mixedMoved = mixed;
    mixedMoved[row] += 1.0;
    auto original = balancedLogistic(data, mixed, rng, 226u);
    original->setFreshLatentsAfterChange(false);
    original->run(3, 0, results);
    original->setWeights(mixedMoved.data());
    SamplerStateData state;
    original->getState(state);
    auto copy = balancedLogistic(data, mixedMoved, newRng, 227u);
    copy->setFreshLatentsAfterChange(false);
    check(copy->setState(state, nullptr), "pgrows: the state in");
    bool agree = true;
    std::vector<std::uint64_t> steps, copySteps;
    for (int sweep = 0; sweep < 3; ++sweep) {
      steps.push_back(stepsPerSweep(*original, 1)[0]);
      copySteps.push_back(stepsPerSweep(*copy, 1)[0]);
      const auto& fits = TestPeer::totalFitsInForest(original->chain(0), 0);
      const auto& copyFits = TestPeer::totalFitsInForest(copy->chain(0), 0);
      for (std::size_t i = 0; i < samplerN; ++i)
        agree = agree && std::fabs(fits[i] - copyFits[i]) < 1e-9;
    }
    const std::string name(lastOnly ? "only the last row" : "all but the first");
    check(state.chains[0].markedRows == std::vector<std::size_t>{row},
          ("pgrows: " + name + " past the floor, the state lists the moved row")
            .c_str());
    check(steps == copySteps && agree,
          ("pgrows: " + name + " past the floor, a new sampler holding the "
           "state steps and fits as the stored one")
            .c_str());
    ext_rng_destroy(rng);
    ext_rng_destroy(newRng);
  }

  // a setter, or the state put in again, as a live sampler's own setState is
  for (const bool again : {false, true})
    for (const std::size_t swept : {0, 2}) {
      auto original = balancedLogistic(data, counts, rng, 223u);
      if (swept > 0) original->run(swept, 0, results);
      SamplerStateData state;
      original->getState(state);
      auto copy = balancedLogistic(data, counts, newRng, 224u);
      check(copy->setState(state, nullptr), "pgrows: the state in");
      if (again)
        check(copy->setState(state, nullptr), "pgrows: the state in again");
      else
        copy->setWeights(moved.data());
      const bool steps = stepsPerSweep(*copy, 2)[1] != 0;
      const std::string what(again ? "a second install" : "a setter");
      check(steps == (swept == 0),
            ("pgrows: " + what +
             (swept == 0 ? " before the first sweep of either is no change"
                         : " before a new sampler's first sweep counts where "
                           "the stored one had swept"))
              .c_str());
      ext_rng_destroy(rng);
      ext_rng_destroy(newRng);
    }

  // Predictors that no longer separate the rows leave stored leaves empty: every
  // value 0, so the cut points differ too, or 0 but at one row for each other
  // value of a column, the other column's 0 there, so they do not. The stored
  // sampler runs on until its trees have such a leaf.
  for (const bool sameCuts : {false, true}) {
    BalancedData flat = data;
    std::fill(flat.x.begin(), flat.x.end(), 0.0);
    if (sameCuts) {
      for (std::size_t i = 1; i < 4; ++i) flat.x[i] = data.x[i];
      for (std::size_t i = 1; i < 5; ++i)
        flat.x[samplerN + 4 + i] = data.x[samplerN + i];
    }
    auto original = balancedLogistic(data, counts, rng, 225u);
    bool altered = false, cutsDiffer = false, steps = true;
    for (int tries = 0; tries < 500 && !altered; ++tries) {
      original->run(5, 0, results);
      SamplerStateData state;
      original->getState(state);
      auto copy = balancedLogistic(flat, counts, newRng, 226u);
      check(copy->setState(state, flat.x.data(), nullptr, &altered,
                           keepStoreCapacity, true, nullptr, &cutsDiffer),
            "pgrows: the state in");
      steps = stepsPerSweep(*copy, 3) != none;
      ext_rng_destroy(newRng);
    }
    check(altered && cutsDiffer != sameCuts && !steps,
          sameCuts ? "pgrows: a state whose trees the install merges counts as "
                     "a change"
                   : "pgrows: a state installed across cut points counts as a "
                     "change");
    ext_rng_destroy(rng);
  }
  printf("ok: pgrows, a stored history\n");
}

/// What a canceled sweep marked is no change between sweeps. At count 2,000
/// the refresh polls once on a sweep the collapsed move takes, which draws
/// every row fresh, and never on one whose rows step, so a run stopped at
/// its second poll stopped inside the refresh of a sweep whose move marked
/// every row. Every row steps again at later sweeps.
void testCanceledSweepIsNoChange() {
  const BalancedData data;
  const std::vector<double> counts = cycled({2000}, samplerN);
  SamplerOptions options;
  options.numTrees = 5;
  options.nodeScale = 3.0;
  options.updateK = true;
  options.kHyperprior.degreesOfFreedom = 1.5;
  options.kHyperprior.scale = 2.0;
  options.rescaleTrees = true;
  ext_rng* rng = seeded(211u);
  ConstantLeafSampler sampler(data.x.data(), data.y.data(), samplerN, 2,
                              counts.data(), nullptr, ResponseFamily::logistic,
                              1.0, 3.0, 1.0, options, &rng);
  stepsPerSweep(sampler, 2);
  Results results;
  bool stopped = false;
  int calls = 0;
  for (int i = 0; i < 100 && !stopped; ++i) {
    calls = 0;
    std::function<bool()> cancel = [&calls]() { return ++calls >= 2; };
    stopped = sampler.chain(0).run(1, 0, results, nullptr, 0, &cancel);
  }
  const std::vector<std::uint64_t> later = stepsPerSweep(sampler, 20);
  check(stopped && calls == 2 &&
          std::count(later.begin(), later.end(),
                     static_cast<std::uint64_t>(samplerN)) > 0,
        "pgrows: a canceled sweep whose collapsed move marked every row is no "
        "change between sweeps");
  ext_rng_destroy(rng);
  printf("ok: pgrows, a canceled sweep is no change\n");
}

/// A multinomial coupling of \p K categories on fits held fixed, one row an
/// entry of \p fits' columns.
struct HeldCoupling {
  std::size_t n, K;
  std::vector<double> x;
  ColumnStore data;
  std::vector<int> counts, trials;
  std::vector<Forest<ConstantGaussianLeaf>> forests;
  std::unique_ptr<MultinomialForestCombiner<ConstantGaussianLeaf>> combiner;

  HeldCoupling(
    const std::vector<std::vector<double>>& fits,
    std::vector<int> rowTrials
  )
      : n(rowTrials.size()), K(fits.size()), x(n, 0.0), counts(n * K, 0),
        trials(std::move(rowTrials)), forests(K) {
    built(data.build(x.data(), n, 1, 100));
    std::copy(trials.begin(), trials.end(), counts.begin());
    for (std::size_t k = 0; k < K; ++k)
      forests[k].totalFits = fits[k];
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    combiner =
      std::make_unique<MultinomialForestCombiner<ConstantGaussianLeaf>>(
        data,
        spec
      );
  }

  /// One sweep's draws from \p rng, category by category: each row's precision
  /// and working response.
  std::vector<double> sweep(ext_rng* rng) {
    std::vector<double> drawn;
    for (std::size_t k = 0; k < K; ++k) {
      combiner->drawForestGlue(k, rng, forests);
      const ForestResponse formed =
        combiner->formForestResponse(k, forests, nullptr, nullptr);
      drawn.insert(drawn.end(), formed.weights, formed.weights + n);
      drawn.insert(drawn.end(), formed.response, formed.response + n);
    }
    return drawn;
  }
};

/// A multinomial row takes the draw the rule gives a marked row of its trials,
/// times its weight: bitwise the draw named, on both sides of each edge, and
/// the units alone at 1 trial at any log-odds. The categories are two, so a
/// row's log-odds are its second fit and its negative.
void testMultinomialEdges() {
  struct Edge {
    int trials;
    double weight, psi;
    pg::LatentDraw draw;
  };
  constexpr auto rejection = pg::LatentDraw::rejection;
  constexpr auto split = pg::LatentDraw::split;
  const std::vector<Edge> edges = {
    {1, 1.0, 0.5, split},          {1, 1.0, 12.0, split},
    {7, 1.0, 6.6, split},          {8, 1.0, 6.0, rejection},
    {8, 1.0, 5.99, split},         {24, 1.0, 6.0, rejection},
    {24, 1.0, 5.99, split},        {25, 1.0, 4.5, rejection},
    {25, 1.0, 4.49, split},        {1, 50.0, 4.5, rejection},
    {10, 5.0, 4.49, split},        {300, 1.0, 5.71, rejection},
    {300, 1.0, 5.69, split},       {900, 1.0, 3.5, split},
    {2000, 1.0, 0.5, split},       {4999, 1.0, 7.42, split},
    {5000, 1.0, 7.42, rejection},  {5000, 1.0, 7.41, split},
    {49999, 1.0, 9.73, rejection}, {1000000, 1.0, 12.8, rejection}
  };
  const std::size_t n = edges.size();
  std::vector<double> psi(n), weights(n);
  std::vector<int> trials(n);
  for (std::size_t i = 0; i < n; ++i) {
    psi[i] = edges[i].psi;
    weights[i] = edges[i].weight;
    trials[i] = edges[i].trials;
  }
  HeldCoupling rows({std::vector<double>(n, 0.0), psi}, trials);
  rows.combiner->setWeights(weights.data());

  ext_rng* rng = seeded(231u);
  ext_rng* hand = seeded(231u);
  pg::ExtRngWordSource words{hand};
  const std::vector<double> drawn = rows.sweep(rng);
  bool same = true;
  std::uint64_t numRejections = 0;
  for (std::size_t k = 0; k < 2; ++k)
    for (std::size_t i = 0; i < n; ++i) {
      const double b = weights[i] * trials[i];
      const double eta = k == 0 ? -psi[i] : psi[i];
      pg::FreshDraw byHand;
      if (edges[i].draw == rejection) {
        ++numRejections;
        byHand =
          pg::drawRejection(b, std::fabs(eta), 0.25 * b, hand, words, 0.0);
      } else {
        pg::drawSplit(
          b,
          eta,
          0.25 * b,
          hand,
          words,
          [] { return false; },
          0.0,
          byHand
        );
      }
      const double count = k == 0 ? trials[i] : 0.0;
      const double margin = k == 0 ? psi[i] : 0.0;
      const double response =
        weights[i] * (count - 0.5 * trials[i]) / byHand.omega + margin;
      same = same && sameBits(drawn[2 * k * n + i], byHand.omega) &&
             sameBits(drawn[(2 * k + 1) * n + i], response);
    }
  check(
    same && sameStream(rng, hand),
    "pgrows: a multinomial row takes the draw the rule gives its trials, on "
    "both sides of each edge"
  );
  check(
    sameCounts(
      rows.combiner->polyaGammaRows()->counts(),
      countsOf(0, numRejections, 0, 0)
    ),
    "pgrows: a multinomial fit counts its rejection draws"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
  printf("ok: pgrows, multinomial rows at the rule's edges\n");
}

/// No multinomial draw reads what an earlier sweep drew: with the step forced
/// and its region taken down to shape 1, a coupling that has swept under a
/// mask, other counts, weights or a category offset, since put back, or whose
/// fits have moved, draws bitwise what one that never swept draws. A close
/// call is drawn again, so the value its tries start from is never kept.
void testMultinomialDrawsFresh() {
  const std::size_t n = 30, K = 3;
  std::vector<std::vector<double>> fits(K, std::vector<double>(n));
  std::vector<int> trials(n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t k = 0; k < K; ++k)
      fits[k][i] = 0.3 * static_cast<double>((i * (k + 2)) % 11) - 1.5;
    if (i % 5 == 0)
      fits[0][i] += 7.0;
    trials[i] = i % 3 == 0 ? 1 : (i % 3 == 1 ? 5 : 50);
  }
  auto stepForced = [](HeldCoupling& c) {
    c.combiner->polyaGammaRows()->setMethod(LatentMethod::step);
    c.combiner->polyaGammaRows()->setTestSettings(
      LatentTestSettings{.regionScale = 1000.0}
    );
  };

  std::vector<double> mask(n), weights(n), offset(n * K);
  std::vector<int> otherCounts(n * K, 2),
    otherTrials(n, 2 * static_cast<int>(K));
  for (std::size_t i = 0; i < n; ++i) {
    mask[i] = static_cast<double>(i % 2);
    weights[i] = static_cast<double>(1 + i % 4);
  }
  for (std::size_t i = 0; i < n * K; ++i)
    offset[i] = 0.5 * static_cast<double>(i % 5) - 1.0;
  // each change and what puts it back
  const std::vector<std::function<void(HeldCoupling&, bool)>> changes = {
    [&](HeldCoupling& c, bool made) {
      c.combiner->setActiveRows(made ? mask.data() : nullptr);
    },
    [&](HeldCoupling& c, bool made) {
      c.combiner->setWeights(made ? weights.data() : nullptr);
    },
    [&](HeldCoupling& c, bool made) {
      c.combiner->setCategoryOffset(made ? offset.data() : nullptr);
    },
    [&](HeldCoupling& c, bool made) {
      c.combiner->setCounts(
        made ? otherCounts.data() : c.counts.data(),
        made ? otherTrials.data() : c.trials.data()
      );
    },
    [&](HeldCoupling& c, bool made) {
      c.forests[1].totalFits = made ? fits[2] : fits[1];
    }
  };

  ext_rng* rng = seeded(232u);
  ext_rng* freshRng = seeded(233u);
  HeldCoupling swept(fits, trials);
  stepForced(swept);
  bool same = true;
  std::uint32_t seed = 234u;
  for (const auto& change : changes) {
    change(swept, true);
    swept.sweep(rng);
    change(swept, false);
    HeldCoupling fresh(fits, trials);
    stepForced(fresh);
    ext_rng_setSeed(rng, seed);
    ext_rng_setSeed(freshRng, seed++);
    const std::vector<double> a = swept.sweep(rng), b = fresh.sweep(freshRng);
    same = same && sameBits(a.data(), b.data(), a.size()) &&
           sameStream(rng, freshRng);
  }
  const LatentStepCounts counts = swept.combiner->polyaGammaRows()->counts();
  check(
    same && counts.steps == 0 && counts.rejections > 0,
    "pgrows: a multinomial draw reads no earlier one, after a mask, weights, "
    "an offset, counts or moved fits, and never steps"
  );

  PolyaGammaRows* rows = swept.combiner->polyaGammaRows();
  rows->setTestSettings(LatentTestSettings{.widen = 0.05});
  bool redrawn = true;
  for (int s = 0; s < 200; ++s) {
    const std::vector<double> drawn = swept.sweep(rng);
    for (std::size_t k = 0; k < K; ++k)
      for (std::size_t i = 0; i < n; ++i)
        redrawn = redrawn && drawn[2 * k * n + i] > 0.0 &&
                  drawn[2 * k * n + i] != 0.25 * trials[i];
  }
  check(
    redrawn && rows->counts().closeCalls > 0,
    "pgrows: a multinomial close call is drawn again and counted"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(freshRng);
  printf("ok: pgrows, multinomial draws are fresh\n");
}

/// A sampler's multinomial draws are its chain's to count and to force, and
/// carry nothing between sweeps: with the step forced, a sampler that has run
/// under a mask, other counts and an offset and refused a predictor goes on as
/// one created with what it now holds and given its state.
void testMultinomialSampler() {
  const std::size_t n = 60, p = 2, K = 3;
  std::vector<double> x(n * p), offset(n * K), mask(n);
  std::vector<int> counts(n * K), trials(n, 0), first(n * K), firstTrials(n, 6);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 7) % n) / static_cast<double>(n);
    x[n + i] = static_cast<double>((i * 13) % n) / static_cast<double>(n);
    mask[i] = i % 4 == 0 ? 0.0 : 1.0;
    for (std::size_t k = 0; k < K; ++k) {
      counts[k * n + i] =
        static_cast<int>((i * (k + 3)) % 9) + (k == 0 ? 20 : 0);
      trials[i] += counts[k * n + i];
      first[k * n + i] = 2;
      // the first category far from the rest, where whole rows take the
      // rejection draw
      offset[k * n + i] = k == 0 ? 5.0 : 0.1 * static_cast<double>(i % 3);
    }
  }
  auto make = [&](
                const std::vector<int>& c,
                const std::vector<int>& t,
                const double* o,
                ext_rng** rng
              ) {
    SamplerOptions options;
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = c.data();
    spec.trials = t.data();
    spec.offset = o;
    spec.forest.numTrees = 5;
    auto sampler =
      std::make_unique<ConstantLeafSampler>(x.data(), n, p, options, spec, rng);
    sampler->setLatentMethod(LatentMethod::step);
    sampler->setLatentTestSettings(LatentTestSettings{.regionScale = 1000.0});
    return sampler;
  };

  ext_rng* rng = seeded(241u);
  ext_rng* copyRng = seeded(241u);
  auto sampler = make(first, firstTrials, nullptr, &rng);
  Results none;
  sampler->run(3, 0, none);
  bool changed = sampler->setActiveRows(mask.data());
  sampler->run(2, 0, none);
  changed = sampler->setActiveRows(nullptr) && changed;
  changed = sampler->setCounts(counts.data(), trials.data()) && changed;
  sampler->run(2, 0, none);
  sampler->setCategoryOffset(offset.data());
  sampler->run(20, 0, none);
  // a constant column leaves every split on it with an empty child
  const std::vector<double> constant(n, 0.5);
  const std::size_t column = 0;
  const bool refused =
    sampler->updatePredictor(constant.data(), &column, 1, false, false) !=
    PredictorUpdateResult::accepted;

  SamplerStateData state;
  sampler->getState(state);
  auto copy = make(counts, trials, offset.data(), &copyRng);
  const bool installed = restoresExactly(*copy, state, x.data());
  ext_rng_setSeed(rng, 242u);
  ext_rng_setSeed(copyRng, 242u);
  auto draws = [&](ConstantLeafSampler& s) {
    std::vector<double> fits(n * K * 10);
    Results r;
    r.trainingFits = fits.data();
    r.numReportedLocations = K;
    s.run(0, 10, r);
    return fits;
  };
  const std::vector<double> a = draws(*sampler), b = draws(*copy);
  double gap = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i)
    gap = std::max(gap, std::fabs(a[i] - b[i]));
  const LatentStepCounts counted = sampler->chain(0).latentStepCounts();
  printf("pgrows: a multinomial copy: largest gap %.3g\n", gap);
  check(
    changed && refused && installed && gap < 1e-9 && counted.steps == 0 &&
      counted.rejections > 0,
    "pgrows: a multinomial sampler after a mask, new counts, an offset and a "
    "refused predictor goes on as a new one given its state"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(copyRng);
  printf("ok: pgrows, a multinomial sampler\n");
}

} // namespace

void runPgrowsTests() {
  printf("pgrows tests\n");
  testRuleCases();
  testUnitSumEdges();
  testEmptySum();
  testForcedMethods();
  testCloseCallsAndStops();
  testDrawFresh();
  testRejectionRows();
  testBelowCrossover();
  testMarksThroughTheLoop();
  testDrawnShapeDrawsFresh();
  testCancelOnTheStep();
  testRefusalsPutBack();
  testLoopMoments();
  testStepEdgeMoments();
  testLogOddsCrossingTheFloor();
  testLazyStep();
  testCollapsedMoveDrawsFresh();
  testCollapsedMoveRefused();
  testLevelMoveOnTwoThreads();
  testSetDataKeepsLatents();
  testSetDataStartIsNotRead();
  testLargeShapeDrop();
  testFreshAfterChange();
  testStoredHistory();
  testCanceledSweepIsNoChange();
  testMultinomialEdges();
  testMultinomialDrawsFresh();
  testMultinomialSampler();
}
