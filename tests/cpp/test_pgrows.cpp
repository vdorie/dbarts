// The per-row Polya-Gamma draw (pgrows.hpp) and the loops that call it:
//
// - PolyaGammaRows alone: the draw each row takes under the rule and under
//   each forced method, the unit sum drawn ahead of the rule where the rule
//   would give it, what each case charges to the poll, a close call counted
//   and drawn again, and a stop at any charge;
// - the response classes' loops with the fits held fixed: rows of few units
//   to a piece drawn by the rejection draws, bitwise the forced ones; whole
//   rows short of the rejection draws' log-odds bitwise the sum of units,
//   fractional ones the split; no row left at an earlier sweep's value after a
//   close call; a cancel inside a row; and the draws' moments at shapes 0.5 and
//   2.5 against PG(b, psi)'s;
// - setData keeping each row's latent at an unchanged row count, through
//   each response class and, as a start no draw reads, through a sampler;
// - a multinomial fit's rows: the draw each takes at the rule's edges, whatever
//   changed since the last sweep, a close call drawn again.
//
// Each case owns its generators and draws nothing from the shared runif01
// stream.

#include "common.hpp"

#include <bartcore/pgrows.hpp>

#include <cstdint>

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

/// The rejection draws a row of shape \p b takes at \p absPsi.
long numPieces(double b, double absPsi) {
  return std::max(1L, std::lround(std::ceil(b / pg::rejectionPiece(absPsi))));
}

// ---- PolyaGammaRows --------------------------------------------------------

/// The draw \p how names, by the functions of pgdraw.hpp.
pg::FreshDraw drawByHand(
  pg::LatentDraw how,
  double b,
  double psi,
  ext_rng* rng,
  TallyPoll& poll
) {
  pg::ExtRngWordSource words{rng};
  pg::FreshDraw drawn;
  switch (how) {
  case pg::LatentDraw::nonFinite:
    poll.charge(1);
    drawn.omega = kNaN;
    break;
  case pg::LatentDraw::mean:
    poll.charge(1);
    drawn.omega = pg::meanDraw(b, std::fabs(psi));
    break;
  case pg::LatentDraw::rejection:
    pg::drawPieces(b, std::fabs(psi), rng, words, poll, 0.0, drawn);
    break;
  case pg::LatentDraw::split:
    pg::drawSplit(b, psi, rng, words, poll, 0.0, drawn);
    break;
  }
  return drawn;
}

/// Each case of the rule once, from a fresh object: what it draws and what it
/// charges, and that a whole row's split is the sum of its units, bitwise.
void testRuleCases() {
  ext_rng* rng = seeded(11u);
  ext_rng* hand = seeded(11u);
  PolyaGammaRows rows;
  TallyPoll poll;
  double omega = 0.25;
  bool drawn = rows.draw(2.0, kNaN, rng, poll, omega);
  check(
    drawn && std::isnan(omega) && sameStream(rng, hand),
    "pgrows: a non-finite psi gives NaN and draws no number"
  );
  omega = 0.25;
  drawn = rows.draw(2.0, -kInf, rng, poll, omega);
  check(drawn && std::isnan(omega), "pgrows: psi -inf gives NaN");

  omega = 0.25;
  drawn = rows.draw(1.0, 0x1p222, rng, poll, omega);
  check(
    drawn && omega == 0x1p-223 && sameStream(rng, hand),
    "pgrows: past b |psi| 2^222 the mean draw, no number drawn"
  );

  // the tries are read off the same draw made on a twin stream: from the first
  // seed whose draw takes more than one, rng left at that seed's start
  auto drawOfManyTries =
    [&](std::uint32_t seed, pg::LatentDraw how, double b, double psi) {
      pg::FreshDraw byHand;
      do {
        TallyPoll unread;
        ext_rng_setSeed(rng, seed);
        ext_rng_setSeed(hand, seed++);
        byHand = drawByHand(how, b, psi, hand, unread);
      } while (byHand.tries < 2);
      return byHand;
    };
  poll = TallyPoll();
  const pg::FreshDraw rejected =
    drawOfManyTries(12u, pg::LatentDraw::rejection, 80.0, 4.5);
  drawn = rows.draw(80.0, 4.5, rng, poll, omega);
  check(
    drawn && sameBits(omega, rejected.omega) &&
      poll.calls == numPieces(80.0, 4.5) && poll.calls > 1 &&
      poll.charged == rejected.tries,
    "pgrows: a row past the rejection draws' log-odds takes one a piece, "
    "charged its tries at each"
  );

  poll = TallyPoll();
  ext_rng_setSeed(rng, 12u);
  ext_rng_setSeed(hand, 12u);
  drawn = rows.draw(2e3, 0.5, rng, poll, omega);
  double sum = 0.0;
  for (int i = 0; i < 2000; ++i)
    sum += ext_rng_simulatePolyaGamma(hand, 0.5);
  check(
    drawn && sameBits(omega, sum) && sameStream(rng, hand) &&
      poll.calls == 2000 && poll.charged == 2000,
    "pgrows: a whole row is the sum of its units, charged one at a time"
  );

  // the split's charge, exactly: a unit at a time, then the fraction's tries
  // once
  poll = TallyPoll();
  pg::FreshDraw split = drawOfManyTries(13u, pg::LatentDraw::split, 2.5, 0.5);
  drawn = rows.draw(2.5, 0.5, rng, poll, omega);
  check(
    drawn && sameBits(omega, split.omega) && poll.calls == 3 &&
      poll.charged == 2 + split.tries,
    "pgrows: a fractional row takes the split, charged its two units and then "
    "its fraction's tries"
  );
  poll = TallyPoll();
  split = drawOfManyTries(14u, pg::LatentDraw::split, 0.5, 0.5);
  drawn = rows.draw(0.5, 0.5, rng, poll, omega);
  check(
    drawn && sameBits(omega, split.omega) && poll.calls == 1 &&
      poll.charged == split.tries,
    "pgrows: a row below shape 1 draws only the fraction, charged its tries"
  );
  check(rows.closeCalls() == 0, "pgrows: none of these draws is a close call");
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
  printf("ok: pgrows, the rule's cases\n");
}

/// draw() sums a row's units without asking the rule where the rule's answer
/// is the whole split: on a grid across the edges of that shortcut, shapes
/// about 1 and log-odds about the rejection draws' edge and the mean draw's,
/// each row takes the draw selectLatentDraw names, bitwise and charge for
/// charge.
void testUnitSumEdges() {
  const double edge = pg::kRejectionAbsPsi, below = std::nextafter(edge, 0.0);
  bool same = true;
  int numSplits = 0, numOthers = 0;
  for (double b : {0.5, 1.0, 1.5, 2.0, 7.5, 20.0, 999.5, 1000.0, 5000.0})
    for (double psi :
         {0.0,
          -2.0,
          below,
          -below,
          edge,
          -edge,
          -5.0,
          12.0,
          0x1p218,
          0x1p219,
          0x1p220,
          std::nextafter(0x1p222, 0.0),
          0x1p222}) {
      ext_rng* rng = seeded(15u);
      ext_rng* hand = seeded(15u);
      PolyaGammaRows rows;
      TallyPoll poll, handPoll;
      double omega = 0.25 * b;
      const pg::LatentDraw how = pg::selectLatentDraw(b, psi);
      const pg::FreshDraw byHand = drawByHand(how, b, psi, hand, handPoll);
      same = same && rows.draw(b, psi, rng, poll, omega) &&
             sameBits(omega, byHand.omega) && sameStream(rng, hand) &&
             poll.calls == handPoll.calls && poll.charged == handPoll.charged;
      ++(how == pg::LatentDraw::split ? numSplits : numOthers);
      ext_rng_destroy(rng);
      ext_rng_destroy(hand);
    }
  check(
    same && numSplits > 0 && numOthers > 0,
    "pgrows: each row takes the draw the rule names, bitwise, charged as it is"
  );
  printf("ok: pgrows, the edges of the unit sum\n");
}

/// A row of shape 0 is the empty sum under every method at any log-odds: 0, no
/// number drawn, nothing charged.
void testEmptySum() {
  bool empty = true;
  for (LatentMethod method :
       {LatentMethod::rule, LatentMethod::rejection, LatentMethod::split})
    for (double psi : {0.0, -3.0, pg::kRejectionAbsPsi, 40.0, -1e300}) {
      ext_rng* rng = seeded(16u);
      ext_rng* untouched = seeded(16u);
      PolyaGammaRows rows;
      rows.setMethod(method);
      TallyPoll poll;
      double omega = 0.5;
      empty = empty && rows.draw(0.0, psi, rng, poll, omega) &&
              sameBits(omega, 0.0) && sameStream(rng, untouched) &&
              poll.charged == 0;
      ext_rng_destroy(rng);
      ext_rng_destroy(untouched);
    }
  check(
    empty,
    "pgrows: a row of shape 0 is the empty sum, 0, under every method and at "
    "any log-odds"
  );
}

/// The forced methods: the split at every finite row, bitwise the units
/// even where the rule takes the rejection or the mean draw; the rejection
/// draws at every row outside the mean draw's region, those of the units'
/// log-odds included.
void testForcedMethods() {
  ext_rng* rng = seeded(21u);
  ext_rng* hand = seeded(21u);
  PolyaGammaRows rows;
  TallyPoll poll;
  double omega = 0.25;

  rows.setMethod(LatentMethod::split);
  for (double psi : {12.0, 0x1p222}) {
    rows.draw(8.0, psi, rng, poll, omega);
    double sum = 0.0;
    for (int i = 0; i < 8; ++i)
      sum += ext_rng_simulatePolyaGamma(hand, psi);
    check(
      sameBits(omega, sum) && sameStream(rng, hand),
      "pgrows: the forced split draws a whole row as its units"
    );
  }
  rows.draw(2.0, kInf, rng, poll, omega);
  check(
    std::isnan(omega) && sameStream(rng, hand),
    "pgrows: the forced split leaves a non-finite psi NaN"
  );

  rows.setMethod(LatentMethod::rejection);
  bool inPieces = true;
  for (double b : {0.5, 1.0, 2.5, 2000.0})
    for (double psi : {0.0, -1.0, 12.0}) {
      poll = TallyPoll();
      TallyPoll handPoll;
      rows.draw(b, psi, rng, poll, omega);
      const pg::FreshDraw byHand =
        drawByHand(pg::LatentDraw::rejection, b, psi, hand, handPoll);
      inPieces = inPieces && sameBits(omega, byHand.omega) &&
                 poll.calls == numPieces(b, std::fabs(psi));
    }
  check(
    inPieces && sameStream(rng, hand),
    "pgrows: the forced rejection draws take any row, one a piece"
  );
  rows.draw(1.0, 0x1p222, rng, poll, omega);
  const bool mean = omega == 0x1p-223;
  rows.draw(2.0, kInf, rng, poll, omega);
  check(
    mean && std::isnan(omega) && sameStream(rng, hand),
    "pgrows: the forced rejection draws leave the mean draw's region and a "
    "non-finite psi to the rule"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
  printf("ok: pgrows, the forced methods\n");
}

/// Under the test widening a close call is counted and the row drawn again:
/// the value left is the first draw of the stream that is none. A stop at any
/// of a draw's charges ends it, for each case.
void testCloseCallsAndStops() {
  ext_rng* rng = seeded(31u);
  ext_rng* hand = seeded(31u);
  pg::ExtRngWordSource words{hand};
  TallyPoll poll, handPoll;
  constexpr double widen = 0.05;
  for (const auto& [b, psi] :
       {std::pair{8.0, 4.0}, std::pair{2.5, 1.0}, std::pair{0.5, 1.0}}) {
    PolyaGammaRows rows;
    rows.setTestSettings(LatentTestSettings{.widen = widen});
    const bool rejection =
      pg::selectLatentDraw(b, psi) == pg::LatentDraw::rejection;
    bool same = true;
    std::uint64_t closeCalls = 0;
    for (int i = 0; i < 2000; ++i) {
      double omega = 0.25;
      same = same && rows.draw(b, psi, rng, poll, omega);
      pg::FreshDraw byHand;
      do {
        closeCalls += byHand.closeCall;
        if (rejection)
          pg::drawPieces(b, psi, hand, words, handPoll, widen, byHand);
        else
          pg::drawSplit(b, psi, hand, words, handPoll, widen, byHand);
      } while (byHand.closeCall);
      same = same && sameBits(omega, byHand.omega);
    }
    check(
      same && sameStream(rng, hand) && poll.charged == handPoll.charged &&
        closeCalls > 0 && rows.closeCalls() == closeCalls,
      "pgrows: a row whose draw is a close call is drawn again, counted and "
      "charged"
    );
  }

  struct Stop {
    double b, psi;
    long stopAt;
  };
  const Stop stops[] = {
    {8.0, 12.0, 1},
    {9.5, 2.25, 1},
    {9.5, 2.25, 3},
    {9.5, 2.25, 5},
    {2e3, 0.5, 1},
    {2.5, 1.0, 2},
    {2.5, 1.0, 3},
    {0.5, 1.0, 1},
    {3.0, 1.0, 2},
    {1.0, 0x1p222, 1},
    {1.0, kNaN, 1}
  };
  for (const Stop& s : stops) {
    PolyaGammaRows rows;
    TallyPoll stopping;
    stopping.stopAt = s.stopAt;
    double omega = 0.25;
    check(
      !rows.draw(s.b, s.psi, rng, stopping, omega) &&
        stopping.calls == s.stopAt && rows.closeCalls() == 0,
      "pgrows: a draw ends where its poll stops it"
    );
  }
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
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

/// Rows at log-odds +-12 or +-2.5 plus a small fit, every shape over 1: the
/// rule draws each by the rejection draws of its pieces, bitwise the forced
/// ones; logistic at whole and fractional weights, binomial rows and a
/// fixed-shape nbinom.
void testRejectionRows() {
  const std::vector<double> y = binaryRows(), counts = cycled({0, 1, 2, 3});
  const std::vector<double> whole = cycled({8, 20, 50}),
                            fractional = cycled({7.5, 2.5, 1.25}),
                            trials = cycled({1, 2});
  for (int arm = 0; arm < 8; ++arm) {
    const std::vector<double> fits = logOdds(arm < 4 ? 12.0 : 2.5, true);
    auto make = [&]() -> std::unique_ptr<ResponseModel> {
      switch (arm % 4) {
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
    for (ResponseModel* response : {rule.get(), forced.get()})
      response->gammaRows()->setTestSettings(everyRowPolyaGamma);
    if (arm % 4 == 3)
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
      sameBits(rule->latents(), forced->latents(), loopN) && sameStream(a, b),
      "pgrows: rows past the rejection draws' log-odds take them, as the "
      "forced ones"
    );
    ext_rng_destroy(a);
    ext_rng_destroy(b);
  }
  printf("ok: pgrows, the rejection draw through the response classes\n");
}

/// Rows short of the rejection draws' log-odds: whole ones draw as the sum of
/// their units, bitwise, row by row, through LogisticResponse at counts,
/// binomial trials and both, and NBResponse at a fixed shape; fractional ones
/// take the split.
void testUnitRows() {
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
      same && sameStream(a, b),
      "pgrows: logistic whole rows are the sum of their units, bitwise"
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
      same && sameStream(a, b),
      "pgrows: nbinom whole rows are the sum of their units, bitwise"
    );
    ext_rng_destroy(a);
    ext_rng_destroy(b);
  }
  {
    const std::vector<double> fractional = cycled({0.5, 2.5, 10.25, 63.5});
    LogisticResponse response(y.data(), nullptr, fractional.data(), loopN);
    ext_rng* a = seeded(53u);
    ext_rng* b = seeded(53u);
    response.refreshLatents(a, fits.data(), 1.0);
    TallyPoll poll;
    bool same = true;
    for (std::size_t i = 0; i < loopN; ++i)
      same = same && sameBits(
                       response.latents()[i],
                       drawByHand(
                         pg::LatentDraw::split,
                         fractional[i],
                         fits[i],
                         b,
                         poll
                       )
                         .omega
                     );
    check(
      same && sameStream(a, b),
      "pgrows: fractional rows take the split, bitwise"
    );
    ext_rng_destroy(a);
    ext_rng_destroy(b);
  }
  printf("ok: pgrows, unit sums through the response classes\n");
}

/// A refresh draws every row, whatever the last one left there: under a
/// widening that makes close calls, logistic at fractional weights and nbinom
/// at a held and at a drawn shape, the fits held.
void testEveryRowIsDrawn() {
  const std::vector<double> y = binaryRows(),
                            weights = cycled({0.5, 2.5, 7.25}),
                            counts = cycled({0, 1, 4, 2, 7}),
                            fits = logOdds(1.0, true);
  for (int arm = 0; arm < 3; ++arm) {
    std::unique_ptr<ResponseModel> response;
    if (arm == 0)
      response = std::make_unique<LogisticResponse>(
        y.data(),
        nullptr,
        weights.data(),
        loopN
      );
    else
      response = std::make_unique<NBResponse>(
        counts.data(),
        nullptr,
        loopN,
        arm == 1 ? 2.5 : -1.0
      );
    response->gammaRows()->setTestSettings(everyRowPolyaGamma);
    PolyaGammaRows& rows = *response->polyaGammaRows();
    rows.setTestSettings(LatentTestSettings{.widen = 0.01});
    ext_rng* rng = seeded(71u);
    bool everyRow = true;
    for (int sweep = 0; sweep < 200; ++sweep) {
      const std::vector<double> before(
        response->latents(),
        response->latents() + loopN
      );
      response->refreshLatents(rng, fits.data(), 1.0);
      for (std::size_t i = 0; i < loopN; ++i)
        everyRow = everyRow && response->latents()[i] != before[i] &&
                   response->latents()[i] > 0.0;
    }
    check(
      everyRow && rows.closeCalls() > 20,
      "pgrows: a refresh draws every row, one whose draw was a close call again"
    );
    ext_rng_destroy(rng);
  }
  printf("ok: pgrows, every row is drawn\n");
}

/// A cancel through LogisticResponse inside a row: at 2,000 units a row, each
/// charged as it is drawn, the poll falls due in the 33rd, and that row and
/// every later one stay as they were.
void testCancelInsideARow() {
  const std::size_t n = 100, numDrawn = 65536 / 2000;
  const std::vector<double> y = binaryRows(n), large = cycled({2000}, n);
  std::vector<double> fits(n, 0.5);
  LogisticResponse response(y.data(), nullptr, large.data(), n);
  response.gammaRows()->setTestSettings(everyRowPolyaGamma);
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
  bool drawn = true;
  for (std::size_t i = 0; i < numDrawn; ++i)
    drawn = drawn && response.latents()[i] != before[i];
  check(
    canceled && calls == 1 && drawn &&
      sameBits(
        response.latents() + numDrawn,
        before.data() + numDrawn,
        n - numDrawn
      ),
    "pgrows: a cancel inside a row leaves it and every later row as they were"
  );
  ext_rng_destroy(rng);
  printf("ok: pgrows, a cancel inside a row\n");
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

// ---- samplers --------------------------------------------------------------

constexpr std::size_t samplerN = 40;

/// Two predictors of 4 and 5 levels, each of their 20 cells holding two
/// rows, and a response of one 0 and one 1 in every cell.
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

/// setData through each response class, at new weights: at an unchanged row
/// count each row keeps its latent, the working response rebuilt from it
/// under the new weights and the served precisions recomposed (a row of
/// count 0 out at 0); at another count every row starts at its PG(b, 0)
/// mean, b/4, a row of count 0 at its shape as if the count were 1. Logistic
/// at fractional weights, nbinom at a fixed shape with rows of count 0.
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
  const bool kept =
    sameBits(logistic.latents(), drawn.data(), loopN) && rebuilt;
  const std::size_t fewer = loopN - 2;
  logistic.refreshLatents(rng, fits.data(), 1.0);
  logistic.setData(y.data(), nullptr, moved.data(), nullptr, nullptr, fewer,
                   nullptr);
  bool cold = true;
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

/// A one-chain logistic sampler on \p data at \p weights, its latents
/// Polya-Gamma whatever the weight and its generator seeded at \p seed.
std::unique_ptr<ConstantLeafSampler>
balancedLogistic(const BalancedData& data, const std::vector<double>& weights,
                 ext_rng*& rng, std::uint32_t seed) {
  SamplerOptions options;
  options.numTrees = 5;
  rng = seeded(seed);
  auto sampler = std::make_unique<ConstantLeafSampler>(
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
  sampler->setGammaRowTestSettings(everyRowPolyaGamma);
  return sampler;
}

/// The latents setData keeps are a starting value only: a sampler whose latents
/// were set to cold values before setData draws bitwise as its twin that kept
/// them, at whole and at fractional weights.
void testSetDataStartIsNotRead() {
  const BalancedData data;
  struct Case {
    const char* name;
    std::vector<double> weights;
  };
  const std::vector<Case> cases = {
    {"whole weights", cycled({1, 2, 3}, samplerN)},
    {"fractional weights", cycled({0.375, 2.5, 1.25}, samplerN)},
  };
  for (const Case& c : cases) {
    ext_rng *rngA = nullptr, *rngB = nullptr;
    auto a = balancedLogistic(data, c.weights, rngA, 181u);
    auto b = balancedLogistic(data, c.weights, rngB, 181u);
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
    char label[200];
    std::snprintf(
      label,
      sizeof label,
      "pgrows: after setData a sampler started from cold latents draws "
      "bitwise as its twin that kept them, at %s",
      c.name
    );
    check(
      startsDiffer &&
        sameBits(a->latents(0), b->latents(0), samplerN) &&
        TestPeer::treeFits(a->chain(0)) == TestPeer::treeFits(b->chain(0)),
      label
    );
    ext_rng_destroy(rngA);
    ext_rng_destroy(rngB);
  }
  printf("ok: pgrows, setData's start is not read\n");
}

/// A multinomial coupling of \p K categories on fits held fixed, one row an
/// entry of \p fits' columns. A row's trials are of the first category, up to
/// the largest int, and what is left of them of none.
struct HeldCoupling {
  std::size_t n, K;
  std::vector<double> x;
  ColumnStore data;
  std::vector<int> counts;
  std::vector<double> trials;
  std::vector<Forest<ConstantGaussianLeaf>> forests;
  std::unique_ptr<MultinomialForestCombiner<ConstantGaussianLeaf>> combiner;

  HeldCoupling(
    const std::vector<std::vector<double>>& fits,
    std::vector<double> rowTrials
  )
      : n(rowTrials.size()), K(fits.size()), x(n, 0.0), counts(n * K, 0),
        trials(std::move(rowTrials)), forests(K) {
    built(data.build(x.data(), n, 1, 100));
    for (std::size_t i = 0; i < n; ++i)
      counts[i] = firstCount(i);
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
    combiner->gammaRows()->setTestSettings(everyRowPolyaGamma);
  }

  int firstCount(std::size_t i) const {
    return static_cast<int>(
      std::min<double>(trials[i], std::numeric_limits<int>::max())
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

/// A multinomial row takes the draw the rule gives a row of its trials,
/// times its weight: bitwise the draw named, on both sides of each edge, and
/// the units alone at 1 trial at any log-odds, trials past an int among them.
/// The categories are two, so a row's log-odds are its second fit and its
/// negative.
void testMultinomialEdges() {
  struct Edge {
    double trials, weight, psi;
    pg::LatentDraw draw;
  };
  constexpr auto rejection = pg::LatentDraw::rejection;
  constexpr auto split = pg::LatentDraw::split;
  const std::vector<Edge> edges = {
    {1, 1.0, 0.5, split},           {1, 1.0, 12.0, split},
    {2, 1.0, 2.24, split},          {2, 1.0, 2.25, rejection},
    {1, 50.0, 2.24, split},         {1, 50.0, 2.25, rejection},
    {300, 1.0, 2.24, split},        {300, 1.0, 5.7, rejection},
    {2000, 1.0, 0.5, split},        {2000, 1.0, 2.25, rejection},
    {49999, 1.0, 9.73, rejection},  {1000000, 1.0, 12.8, rejection},
    {6e9, 1.0, 25.0, rejection},    {6e9, 1e6, 40.0, rejection}
  };
  const std::size_t n = edges.size();
  std::vector<double> psi(n), weights(n), trials(n);
  for (std::size_t i = 0; i < n; ++i) {
    psi[i] = edges[i].psi;
    weights[i] = edges[i].weight;
    trials[i] = edges[i].trials;
  }
  HeldCoupling rows({std::vector<double>(n, 0.0), psi}, trials);
  rows.combiner->setWeights(weights.data());

  ext_rng* rng = seeded(231u);
  ext_rng* hand = seeded(231u);
  TallyPoll poll;
  const std::vector<double> drawn = rows.sweep(rng);
  bool same = true;
  for (std::size_t k = 0; k < 2; ++k)
    for (std::size_t i = 0; i < n; ++i) {
      const double b = weights[i] * trials[i];
      const double eta = k == 0 ? -psi[i] : psi[i];
      const pg::FreshDraw byHand =
        drawByHand(edges[i].draw, b, eta, hand, poll);
      const double count = k == 0 ? rows.firstCount(i) : 0;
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
  ext_rng_destroy(rng);
  ext_rng_destroy(hand);
  printf("ok: pgrows, multinomial rows at the rule's edges\n");
}

/// No multinomial draw reads what an earlier sweep drew: a coupling that has
/// swept under a mask, other counts, weights or a category offset, since put
/// back, or whose fits have moved, draws bitwise what one that never swept
/// draws. A row whose draw is a close call is drawn again.
void testMultinomialReadsNoSweep() {
  const std::size_t n = 30, K = 3;
  std::vector<std::vector<double>> fits(K, std::vector<double>(n));
  std::vector<double> trials(n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t k = 0; k < K; ++k)
      fits[k][i] = 0.3 * static_cast<double>((i * (k + 2)) % 11) - 1.5;
    if (i % 5 == 0)
      fits[0][i] += 7.0;
    trials[i] = i % 3 == 0 ? 1 : (i % 3 == 1 ? 5 : 50);
  }
  std::vector<double> mask(n), weights(n), offset(n * K);
  std::vector<int> otherCounts(n * K, 2);
  std::vector<double> otherTrials(n, 2 * static_cast<int>(K));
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
  bool same = true;
  std::uint32_t seed = 234u;
  for (const auto& change : changes) {
    change(swept, true);
    swept.sweep(rng);
    change(swept, false);
    HeldCoupling fresh(fits, trials);
    ext_rng_setSeed(rng, seed);
    ext_rng_setSeed(freshRng, seed++);
    const std::vector<double> a = swept.sweep(rng), b = fresh.sweep(freshRng);
    same = same && sameBits(a.data(), b.data(), a.size()) &&
           sameStream(rng, freshRng);
  }
  check(
    same,
    "pgrows: a multinomial draw reads no earlier one, after a mask, weights, "
    "an offset, counts or moved fits"
  );

  PolyaGammaRows* rows = swept.combiner->polyaGammaRows();
  rows->setTestSettings(LatentTestSettings{.widen = 0.05});
  bool redrawn = true;
  std::vector<double> before(2 * K * n, 0.0);
  for (int s = 0; s < 200; ++s) {
    std::vector<double> drawn = swept.sweep(rng);
    for (std::size_t k = 0; k < K; ++k)
      for (std::size_t i = 0; i < n; ++i)
        redrawn = redrawn && drawn[2 * k * n + i] > 0.0 &&
                  drawn[2 * k * n + i] != before[2 * k * n + i];
    before = std::move(drawn);
  }
  check(
    redrawn && rows->closeCalls() > 0,
    "pgrows: a multinomial close call is drawn again and counted"
  );
  ext_rng_destroy(rng);
  ext_rng_destroy(freshRng);
  printf("ok: pgrows, multinomial draws read no earlier sweep\n");
}

/// A sampler's multinomial draws carry nothing between sweeps: one that has run
/// under a mask, other counts and an offset and refused a predictor goes on as
/// one created with what it now holds and given its state.
void testMultinomialSampler() {
  const std::size_t n = 60, p = 2, K = 3;
  std::vector<double> x(n * p), offset(n * K), mask(n);
  std::vector<int> counts(n * K), first(n * K);
  std::vector<double> trials(n, 0), firstTrials(n, 6);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 7) % n) / static_cast<double>(n);
    x[n + i] = static_cast<double>((i * 13) % n) / static_cast<double>(n);
    mask[i] = i % 4 == 0 ? 0.0 : 1.0;
    for (std::size_t k = 0; k < K; ++k) {
      counts[k * n + i] =
        static_cast<int>((i * (k + 3)) % 9) + (k == 0 ? 20 : 0);
      trials[i] += static_cast<double>(counts[k * n + i]);
      first[k * n + i] = 2;
      // the first category far from the rest, where whole rows take the
      // rejection draw
      offset[k * n + i] = k == 0 ? 5.0 : 0.1 * static_cast<double>(i % 3);
    }
  }
  auto make = [&](
                const std::vector<int>& c,
                const std::vector<double>& t,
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
    return std::make_unique<ConstantLeafSampler>(
      x.data(),
      n,
      p,
      options,
      spec,
      rng
    );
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
  printf("pgrows: a multinomial copy: largest gap %.3g\n", gap);
  check(
    changed && refused && installed && gap < 1e-9,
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
  testRejectionRows();
  testUnitRows();
  testEveryRowIsDrawn();
  testCancelInsideARow();
  testLoopMoments();
  testSetDataKeepsLatents();
  testSetDataStartIsNotRead();
  testMultinomialEdges();
  testMultinomialReadsNoSweep();
  testMultinomialSampler();
}
