// The end-of-sweep check (Chain::checkSweep): what it reads and reports, where
// a run stops and what the chain holds after.

#include "common.hpp"

#include <atomic>
#include <chrono>
#include <stdexcept>
#include <thread>

namespace {

const double nan = std::numeric_limits<double>::quiet_NaN();

/// One data set for every family: a gaussian response, a positive one for
/// aft, binary, three ordered categories, counts, a treatment and the one-hot
/// counts of three unordered categories.
struct SweepData {
  static constexpr size_t n = 120, p = 3, nTest = 20, K = 3;
  std::vector<double> x, xTest, y, positive, binary, ordinal, counts, z,
    status;
  std::vector<int> categoryCounts;
  std::vector<double> trials;

  SweepData()
    : x(n * p), xTest(nTest * p), y(n), positive(n), binary(n), ordinal(n),
      counts(n), z(n), status(n, 1.0), categoryCounts(n * K, 0),
      trials(n, 1) {
    std::uint64_t saved = rngState;
    rngState = 20261213u;
    for (double& v : x) v = runif01();
    for (double& v : xTest) v = runif01();
    for (size_t i = 0; i < n; ++i) {
      double eta = std::sin(3.0 * x[i]) + x[i + n];
      double noise = runif01() - 0.5;
      y[i] = eta + 0.3 * noise;
      positive[i] = std::exp(0.5 * eta + 0.2 * noise);
      binary[i] = eta + noise > 0.9 ? 1.0 : 0.0;
      ordinal[i] = x[i] < 0.35 ? 1.0 : x[i] < 0.65 ? 2.0 : 3.0;
      counts[i] = std::floor(4.0 * x[i] + 2.0 * runif01());
      z[i] = runif01() < 0.5 ? 1.0 : 0.0;
      size_t label = x[i + n] < 0.34 ? 0 : x[i + n] < 0.67 ? 1 : 2;
      categoryCounts[label * n + i] = 1;
    }
    rngState = saved;
  }
};

std::vector<ext_rng*> seededRngs(size_t numChains, unsigned seed) {
  std::vector<ext_rng*> rngs(numChains);
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], seed + static_cast<unsigned>(c));
  }
  return rngs;
}

void destroyRngs(std::vector<ext_rng*>& rngs) {
  for (size_t c = rngs.size(); c > 0; --c) ext_rng_destroy(rngs[c - 1]);
  rngs.clear();
}

/// A drawn k under chi(1.5, 2), five trees, one chain.
SamplerOptions drawnKOptions() {
  SamplerOptions options;
  options.numTrees = 5;
  options.numChains = 1;
  options.numThreads = 1;
  options.updateK = true;
  options.kHyperprior.degreesOfFreedom = 1.5;
  options.kHyperprior.scale = 2.0;
  return options;
}

template <typename S>
std::unique_ptr<S> buildSampler(const SweepData& data, const double* response,
                                ResponseFamily family,
                                const SamplerOptions& options,
                                std::vector<ext_rng*>& rngs, unsigned seed) {
  rngs = seededRngs(options.numChains, seed);
  return std::make_unique<S>(data.x.data(), response, SweepData::n,
                             SweepData::p, nullptr, nullptr, family, 1.0, 3.0,
                             0.37804942330213542, options, rngs.data());
}

void arm(NonFiniteQuantity quantity, size_t chainIndex, size_t sweep,
         bool grow) {
  SweepCheckHooks& hooks = sweepCheckHooks();
  hooks.quantity.store(static_cast<int>(quantity));
  hooks.chainIndex.store(chainIndex);
  hooks.sweep.store(sweep);
  hooks.grow.store(grow);
  hooks.armed.store(true);
}

void disarm() { sweepCheckHooks().armed.store(false); }

/// A thrown NonFiniteSweep's fields and message, kept past its catch.
struct SweepReport {
  std::size_t chainIndex = 0;
  std::size_t sweep = 0;
  bool grow = false;
  NonFiniteQuantity quantity = NonFiniteQuantity::none;
  std::size_t forest = 0;
  std::string message;
  const char* what() const { return message.c_str(); }
};

/// Runs \p body, returning what the NonFiniteSweep it throws reports through
/// \p caught; false where it throws nothing or something else.
template <typename Body>
bool throwsNonFinite(Body&& body, SweepReport* caught = nullptr) {
  try {
    body();
  } catch (const NonFiniteSweep& error) {
    if (caught != nullptr)
      *caught = SweepReport{error.chainIndex, error.sweep,   error.grow,
                            error.quantity,   error.forest, error.what()};
    return true;
  } catch (...) {
    return false;
  }
  return false;
}

bool reports(const std::pair<NonFiniteQuantity, size_t>& found,
             NonFiniteQuantity quantity, size_t forest) {
  return found.first == quantity && found.second == forest;
}

/// The check over a chain one clean sweep has left: nothing reported; then a
/// NaN and an Inf, each put where the check reads it and taken back, reported
/// as their quantity and forest. A drawn sigma, a variance surface and a
/// coupling's amplitudes are read where the chain has them; a statistic only
/// where a k draw reads it, and sigma only where it is drawn.
template <IntegrableLeafModel L, typename R>
void checkDetection(Chain<L, R>& chain, size_t numForests,
                    const std::string& name, bool hasVariance = false,
                    bool hasAmplitudes = false) {
  auto label = [&](const char* what) {
    static std::string text;
    text = "sweep check, " + name + ": " + what;
    return text.c_str();
  };
  check(reports(TestPeer::firstNonFinite(chain), NonFiniteQuantity::none, 0),
        label("a clean chain reports nothing"));
  const double bad[2] = {nan, HUGE_VAL};
  // an interior row and the last, which a check stopping one short misses
  const size_t rows[2] = {SweepData::n / 2, SweepData::n - 1};
  bool fits = true, sigma = true, variances = true, amplitudes = true,
       statistic = true, unread = true;
  for (double v : bad) {
    for (size_t f = 0; f < numForests; ++f) {
      std::vector<double>& totals = TestPeer::forestTotals(chain, f);
      for (size_t row : rows) {
        double kept = totals[row];
        totals[row] = v;
        fits &= reports(TestPeer::firstNonFinite(chain),
                        NonFiniteQuantity::fittedValues, f);
        totals[row] = kept;
      }
    }
    double& sigmaRef = TestPeer::sigma(chain);
    double keptSigma = sigmaRef;
    sigmaRef = v;
    sigma &= reports(TestPeer::firstNonFinite(chain),
                     TestPeer::sigmaIsDrawn(chain)
                       ? NonFiniteQuantity::sigma
                       : NonFiniteQuantity::none,
                     0);
    sigmaRef = keptSigma;
    if (hasVariance) {
      std::vector<double>& surface = TestPeer::varianceSurface(chain);
      for (size_t row : rows) {
        double kept = surface[row];
        surface[row] = v;
        variances &= reports(TestPeer::firstNonFinite(chain),
                             NonFiniteQuantity::fittedVariances, 0);
        surface[row] = kept;
      }
    }
    // an amplitude coupling is a constant-leaf model
    if constexpr (!VectorLeafModel<L>) {
      if (hasAmplitudes) {
        std::vector<double>& values = TestPeer::amplitudes(chain);
        for (size_t j : {size_t(0), values.size() - 1}) {
          double kept = values[j];
          values[j] = v;
          amplitudes &=
            reports(TestPeer::firstNonFinite(chain),
                    NonFiniteQuantity::fittedValues, j == 0 ? 0 : numForests - 1);
          values[j] = kept;
        }
      }
    }
    for (size_t f = 0; f < numForests; ++f) {
      double& sum = TestPeer::kSumSquares(chain, f);
      double kept = sum;
      sum = v;
      if (TestPeer::readsKStatistic(chain, f))
        statistic &= reports(TestPeer::firstNonFinite(chain),
                             NonFiniteQuantity::leafValues, f);
      else
        unread &= reports(TestPeer::firstNonFinite(chain),
                          NonFiniteQuantity::none, 0);
      sum = kept;
    }
  }
  check(fits, label("a forest's fits are reported with the forest"));
  check(sigma, label("sigma is reported where it is drawn, and only there"));
  check(variances, label("the variance surface is reported"));
  check(amplitudes, label("an amplitude is reported with its forest"));
  check(statistic, label("k's statistic is reported where k is drawn"));
  check(unread, label("a statistic no k draw reads is not reported"));
  check(reports(TestPeer::firstNonFinite(chain), NonFiniteQuantity::none, 0),
        label("the chain reads clean once the values are put back"));
}

template <IntegrableLeafModel L, typename R = double>
void detectionOverLeaf(const SweepData& data, SamplerOptions options,
                       const std::string& name, unsigned seed) {
  std::vector<ext_rng*> rngs;
  auto sampler = buildSampler<Sampler<L, R>>(
    data, data.y.data(), ResponseFamily::gaussian, options, rngs, seed);
  Results none;
  sampler->run(0, 2, none);
  checkDetection(sampler->chain(0), 1, name);
  destroyRngs(rngs);
}

void testDetection() {
  SweepData data;
  SamplerOptions drawn = drawnKOptions();

  detectionOverLeaf<ConstantGaussianLeaf>(data, drawn, "constant leaf", 101);
  detectionOverLeaf<ConstantGaussianLeaf, float>(data, drawn,
                                                 "constant leaf, fp32", 102);
  const std::int8_t directions[] = {1, 0, 0};
  SamplerOptions monotone = drawn;
  monotone.monotoneDirections = directions;
  detectionOverLeaf<MonotoneConstantGaussianLeaf>(data, monotone,
                                                  "monotone leaf", 103);
  const std::size_t covariates[] = {0};
  SamplerOptions linear = drawn;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  detectionOverLeaf<LinearGaussianLeaf>(data, linear, "linear leaf", 104);
  SamplerOptions fixedK = drawn;
  fixedK.updateK = false;
  detectionOverLeaf<ConstantGaussianLeaf>(data, fixedK, "fixed k", 106);

  // the families, constant leaf
  struct FamilyArm {
    const char* name;
    ResponseFamily family;
    const double* response;
  };
  const FamilyArm families[] = {
    {"probit", ResponseFamily::probit, data.binary.data()},
    {"logistic", ResponseFamily::logistic, data.binary.data()},
    {"aft", ResponseFamily::aft, data.positive.data()},
    {"ordinal", ResponseFamily::ordinal, data.ordinal.data()},
    {"negative binomial", ResponseFamily::nbinom, data.counts.data()}};
  unsigned seed = 110;
  for (const FamilyArm& arm : families) {
    SamplerOptions options = drawn;
    if (arm.family == ResponseFamily::aft)
      options.survivalStatus = data.status.data();
    if (arm.family == ResponseFamily::ordinal) options.numCategories = 3;
    if (arm.family == ResponseFamily::nbinom) options.shape = -1.0;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, arm.response, arm.family, options, rngs, seed++);
    Results none;
    sampler->run(0, 2, none);
    if (arm.family == ResponseFamily::aft)
      check(TestPeer::sigmaIsDrawn(sampler->chain(0)),
            "sweep check: aft draws sigma, so its sigma case is read");
    checkDetection(sampler->chain(0), 1, arm.name);
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, drawn, rngs, 120);
    Results none;
    sampler->run(0, 2, none);
    check(TestPeer::sigmaIsDrawn(sampler->chain(0)),
          "sweep check: gaussian draws sigma, so its sigma case is read");
    destroyRngs(rngs);
  }

  // multinomial: K forests
  {
    std::vector<ext_rng*> rngs = seededRngs(1, 121);
    MultinomialSpec spec;
    spec.numCategories = SweepData::K;
    spec.counts = data.categoryCounts.data();
    spec.trials = data.trials.data();
    spec.forest.numTrees = 5;
    Sampler<ConstantGaussianLeaf> sampler(data.x.data(), SweepData::n,
                                          SweepData::p, drawn, spec,
                                          rngs.data());
    Results none;
    sampler.run(0, 2, none);
    checkDetection(sampler.chain(0), SweepData::K, "multinomial");
    destroyRngs(rngs);
  }
  // BCF: two forests and their amplitudes
  {
    std::vector<ext_rng*> rngs = seededRngs(1, 122);
    AmplitudeSpec spec;
    spec.mu.numTrees = 5;
    spec.tau.numTrees = 3;
    spec.z = data.z.data();
    ConstantLeafSampler sampler(data.x.data(), data.y.data(), SweepData::n,
                                SweepData::p, nullptr, nullptr, 1.0, 3.0,
                                0.37804942330213542, drawn, spec, rngs.data());
    Results none;
    sampler.run(0, 2, none);
    checkDetection(sampler.chain(0), 2, "BCF", false, true);
    destroyRngs(rngs);
  }
  // heteroscedastic
  {
    SamplerOptions options = drawn;
    options.numVarianceTrees = 3;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, options, rngs, 123);
    Results none;
    sampler->run(0, 2, none);
    checkDetection(sampler->chain(0), 1, "variance forest", true);
    destroyRngs(rngs);
  }
  printf("ok: the sweep check reads every value it names and no other\n");
}

/// Two forests sharing one k: each sharer's statistic finite on its own,
/// their standardized sum past the largest double, is reported at the first.
void testSharedStatistic() {
  SweepData data;
  SamplerOptions options = drawnKOptions();
  options.nodeScale = 0.5;
  AmplitudeSpec spec;
  spec.family = ResponseFamily::gaussian;
  spec.forests.resize(2);
  spec.forests[0].forest.numTrees = 5;
  spec.forests[1].forest.numTrees = 15;
  std::vector<ext_rng*> rngs = seededRngs(1, 130);
  ConstantLeafSampler sampler(data.x.data(), data.y.data(), SweepData::n,
                              SweepData::p, nullptr, nullptr, 1.0, 3.0,
                              0.37804942330213542, options, spec, rngs.data());
  Results none;
  sampler.run(0, 1, none);
  Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
  bool shared = TestPeer::sharers(chain).size() == 2 &&
                TestPeer::readsKStatistic(chain, 0) &&
                !TestPeer::readsKStatistic(chain, 1);
  bool eachFinite = true;
  for (size_t f = 0; f < 2; ++f) {
    double scale = TestPeer::leafScale(chain, f);
    double sum = 0.75 * DBL_MAX * scale * scale;
    eachFinite &= std::isfinite(sum) && scale < 1.0;
    TestPeer::kSumSquares(chain, f) = sum;
  }
  check(shared && eachFinite,
        "sweep check, shared k: the first sharer reads the group's statistic "
        "and each sharer's is finite");
  check(reports(TestPeer::firstNonFinite(chain), NonFiniteQuantity::leafValues,
                0),
        "sweep check, shared k: a standardized sum past the largest double is "
        "reported at the first sharer");
  destroyRngs(rngs);
  printf("ok: the sweep check reads a shared k's statistic as the draw does\n");
}

struct DrawCount {
  size_t calls = 0;
};
int countDraw(void* context, const DrawInfo*) {
  ++static_cast<DrawCount*>(context)->calls;
  return 0;
}

/// A run whose chain holds a NaN leaf stops at its next sweep, burn-in or
/// kept, naming the fitted values, the chain and the sweep counted across
/// runs; k is as the sweep found it, nothing is stored and the observer is
/// not called.
void testRunStops() {
  SweepData data;
  const bool burnIn[2] = {false, true};
  for (bool burn : burnIn) {
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, drawnKOptions(), rngs,
      burn ? 141 : 140);
    Results none;
    sampler->run(0, 3, none);
    Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
    for (size_t t = 0; t < 2; ++t)
      for (double& mu : TestPeer::muByTree(chain, t)) mu = nan;
    TestPeer::rebuildTotalFits(chain);
    double kBefore = TestPeer::forestK(chain);

    std::vector<double> sigma(2, 7.0), k(2, 7.0);
    Results results;
    results.sigma = sigma.data();
    results.k = k.data();
    DrawCount count;
    DrawHook hook{&countDraw, &count};
    SweepReport error;
    bool threw = throwsNonFinite(
      [&]() { sampler->run(burn ? 3 : 0, 2, results, {}, {}, hook); },
      &error);
    std::string what = burn ? "sweep check, at a burn-in sweep: "
                            : "sweep check, at a kept sweep: ";
    check(threw && error.quantity == NonFiniteQuantity::fittedValues &&
            error.chainIndex == 0 && error.sweep == 4 && !error.grow &&
            TestPeer::sweepCount(chain) == 4,
          (what + "the run stops naming the fitted values, chain 1 and the "
                  "fourth sweep of the chain")
            .c_str());
    check(std::string(error.what())
              .rfind("the fit stopped at chain 1, sweep 4: the fitted values "
                     "are no longer finite (k = ",
                     0) == 0,
          (what + "the message names the chain, the sweep and the quantity")
            .c_str());
    const std::string cause = "). A very large response or offset can cause "
                              "this. So can a very small scale in k's prior.";
    const std::string message = error.what();
    check(message.size() > cause.size() &&
            message.compare(message.size() - cause.size(), cause.size(),
                            cause) == 0,
          (what + "a drawn k ends the message with the cause, not \"fixed\"")
            .c_str());
    check(TestPeer::forestK(chain) == kBefore,
          (what + "k is as the sweep found it").c_str());
    check(sigma[0] == 7.0 && sigma[1] == 7.0 && k[0] == 7.0 && k[1] == 7.0 &&
            count.calls == 0,
          (what + "nothing is stored and the observer is not called").c_str());
    destroyRngs(rngs);
  }
  printf("ok: a sweep that leaves a NaN stops the run before it is kept\n");
}

/// The knob places a failure at a chosen chain and sweep: chain 2 of two is
/// named on two threads, the other stopping at a sweep boundary, and on one,
/// after chain 1 has finished; the count runs across runs and restarts at a
/// set state; the message reads a fixed k and every forest's k.
void testPlacedFailure() {
  SweepData data;
  for (size_t numThreads = 1; numThreads <= 2; ++numThreads) {
    SamplerOptions options = drawnKOptions();
    options.numChains = 2;
    options.numThreads = numThreads;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, options, rngs, 150);
    const size_t numSweeps = numThreads == 1 ? 5 : 2000;
    arm(NonFiniteQuantity::sigma, 1, 3, false);
    Results none;
    SweepReport error;
    // on two threads chain 1 is held at its sweep 3 until chain 2 has begun
    // the sweep that fails, and goes slowly from there, so that how the
    // threads are scheduled does not decide how far it gets. The wait ends
    // after some seconds whatever chain 2 does, and the pauses leave chain 2
    // seconds to fail in before chain 1 could finish
    std::atomic<bool> failingSweepBegun(false);
    auto hold = [&](ChainView&, size_t chainIndex, size_t sweepIndex, bool) {
      if (chainIndex == 1) {
        if (sweepIndex == 2) failingSweepBegun.store(true);
        return false;
      }
      if (sweepIndex < 2) return false;
      if (sweepIndex == 2) {
        auto limit =
          std::chrono::steady_clock::now() + std::chrono::seconds(5);
        while (!failingSweepBegun.load() &&
               std::chrono::steady_clock::now() < limit)
          std::this_thread::sleep_for(std::chrono::milliseconds(1));
      }
      std::this_thread::sleep_for(std::chrono::milliseconds(1));
      return false;
    };
    const SweepHook onSweep = numThreads == 1 ? SweepHook() : sweepHookOf(hold);
    bool threw = throwsNonFinite(
      [&]() { sampler->run(0, numSweeps, none, {}, onSweep); }, &error);
    disarm();
    size_t first = TestPeer::sweepCount(sampler->chain(0));
    bool named = threw && error.chainIndex == 1 && error.sweep == 3 &&
                 error.quantity == NonFiniteQuantity::sigma &&
                 TestPeer::sweepCount(sampler->chain(1)) == 3 &&
                 std::string(error.what()).rfind(
                   "the fit stopped at chain 2, sweep 3: sigma is no longer "
                   "finite",
                   0) == 0;
    if (numThreads == 1)
      check(named && first == numSweeps,
            "sweep check, one thread: chain 1 finishes and chain 2's failure "
            "is raised");
    else
      check(named && first < numSweeps,
            "sweep check, two threads: chain 2's failure is raised and chain "
            "1 stops at a sweep boundary");
    destroyRngs(rngs);
  }

  {
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, drawnKOptions(), rngs,
      151);
    Results none;
    sampler->run(0, 3, none);
    arm(NonFiniteQuantity::fittedValues, 0, 5, false);
    SweepReport error;
    bool across = throwsNonFinite([&]() { sampler->run(0, 3, none); }, &error) &&
                  error.sweep == 5;
    disarm();
    check(across, "sweep check: the sweep counts across runs (run(0, 3), then "
                  "the next run's second sweep is sweep 5)");
    SamplerStateData state;
    sampler->getState(state);
    check(sampler->setState(state, data.x.data()),
          "sweep check: the chain's state is taken back");
    arm(NonFiniteQuantity::fittedValues, 0, 2, false);
    bool restarted =
      throwsNonFinite([&]() { sampler->run(0, 3, none); }, &error) &&
      error.sweep == 2;
    disarm();
    check(restarted, "sweep check: a set state restarts the count");
    destroyRngs(rngs);
  }

  {
    SamplerOptions fixedK = drawnKOptions();
    fixedK.updateK = false;
    fixedK.k = 1e-12;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, fixedK, rngs, 152);
    arm(NonFiniteQuantity::leafValues, 0, 1, false);
    Results none;
    SweepReport error;
    bool threw = throwsNonFinite([&]() { sampler->run(0, 1, none); }, &error);
    disarm();
    check(threw && std::string(error.what()) ==
                     "the fit stopped at chain 1, sweep 1: k cannot be drawn, "
                     "because the leaf values are too large or are not "
                     "numbers (k = 1e-12, fixed). A very large response or "
                     "offset can cause this. So can a very small k. There can "
                     "be other causes.",
          "sweep check: a fixed k reads as fixed, with its own cause");
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs = seededRngs(1, 153);
    AmplitudeSpec spec;
    spec.mu.numTrees = 5;
    spec.tau.numTrees = 3;
    spec.z = data.z.data();
    ConstantLeafSampler sampler(data.x.data(), data.y.data(), SweepData::n,
                                SweepData::p, nullptr, nullptr, 1.0, 3.0,
                                0.37804942330213542, drawnKOptions(), spec,
                                rngs.data());
    Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
    TestPeer::forestKAt(chain, 0) = 0.5;
    TestPeer::forestKAt(chain, 1) = 3.0;
    arm(NonFiniteQuantity::fittedValues, 0, 1, false);
    Results none;
    SweepReport error;
    bool threw = throwsNonFinite([&]() { sampler.run(0, 1, none); }, &error);
    disarm();
    check(threw && std::string(error.what()).find("(k = 0.5 and 3") !=
                     std::string::npos,
          "sweep check: the message gives every forest's k in forest order");
    destroyRngs(rngs);
  }
  printf("ok: a failure placed at a chain and sweep is named as placed\n");
}

/// Grow-from-root sweeps are checked as run sweeps are and counted on their
/// own: a NaN in the response stops the first, the knob names the second and
/// leaves the trees as grown, and a later run's sweeps count from 1.
void testGrowSweeps() {
  SweepData data;
  auto build = [&](std::vector<ext_rng*>& rngs, unsigned seed) {
    SamplerOptions options = drawnKOptions();
    options.numTrees = 10;
    return buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, options, rngs, seed);
  };
  {
    std::vector<ext_rng*> rngs;
    auto sampler = build(rngs, 160);
    TestPeer::mutableWorkingResponse(sampler->chain(0))[7] = nan;
    SweepReport error;
    bool threw =
      throwsNonFinite([&]() { sampler->growFromRoot(3); }, &error);
    check(threw && error.grow && error.sweep == 1 &&
            error.quantity == NonFiniteQuantity::fittedValues &&
            std::string(error.what())
                .rfind("the fit stopped at chain 1, grow sweep 1: ", 0) == 0,
          "sweep check, grow: a NaN in the response stops grow sweep 1");
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs;
    auto sampler = build(rngs, 161);
    arm(NonFiniteQuantity::fittedValues, 0, 2, true);
    SweepReport error;
    bool threw =
      throwsNonFinite([&]() { sampler->growFromRoot(3); }, &error);
    disarm();
    const Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
    size_t grown = 0;
    for (size_t t = 0; t < chain.numTrees(); ++t) {
      std::vector<int32_t> bottoms;
      chain.tree(t).fillBottom(0, bottoms);
      if (bottoms.size() > 1) ++grown;
    }
    check(threw && error.grow && error.sweep == 2 && grown > 0,
          "sweep check, grow: grow sweep 2 is named, and the trees stay as "
          "grown");
    check(TestPeer::sweepCount(chain) == 0,
          "sweep check, grow: grow sweeps leave the sampling count");
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs;
    auto sampler = build(rngs, 162);
    // a sampling sweep 2 armed is not a grow sweep 2
    arm(NonFiniteQuantity::fittedValues, 0, 2, false);
    bool clean = !throwsNonFinite([&]() { sampler->growFromRoot(3); });
    Results none;
    SweepReport error;
    bool threw = throwsNonFinite([&]() { sampler->run(0, 3, none); }, &error);
    disarm();
    check(clean, "sweep check, grow: a clean grow throws nothing, a sampling "
                 "sweep of the same number armed");
    check(threw && !error.grow && error.sweep == 2,
          "sweep check, grow: a run after three grow sweeps counts its "
          "second sweep as sweep 2");
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs = seededRngs(1, 163);
    AmplitudeSpec spec;
    spec.mu.numTrees = 5;
    spec.tau.numTrees = 3;
    spec.z = data.z.data();
    ConstantLeafSampler sampler(data.x.data(), data.y.data(), SweepData::n,
                                SweepData::p, nullptr, nullptr, 1.0, 3.0,
                                0.37804942330213542, drawnKOptions(), spec,
                                rngs.data());
    TestPeer::mutableWorkingResponse(sampler.chain(0))[11] = nan;
    SweepReport error;
    bool threw = throwsNonFinite([&]() { sampler.growFromRoot(2); }, &error);
    check(threw && error.grow && error.sweep == 1 &&
            error.quantity == NonFiniteQuantity::fittedValues &&
            error.forest == 0,
          "sweep check, grow: two forests stop at the first one's fits");
    destroyRngs(rngs);
  }
  printf("ok: grow sweeps are checked and counted on their own\n");
}

/// Whether \p sampler says that \p chains, from 0, diverged in its last run and
/// no other did.
bool reportsChains(const SamplerBase& sampler,
                   const std::vector<std::size_t>& chains) {
  const KDivergenceReport report = sampler.kDivergence();
  std::vector<std::size_t> flagged;
  for (std::size_t c = 0; c < sampler.shape().numChains; ++c)
    if (sampler.kDiverged(c)) flagged.push_back(c);
  return flagged == chains && report.numChains == chains.size() &&
         (chains.empty() || report.firstChain == chains[0]);
}

/// The chain flag the divergence warning reads: set where a sweep leaves a
/// drawn k with no finite draw, its leaves all exactly 0 under a k prior of
/// infinite scale, and only there; cleared by the next run; and the revision
/// that re-arms the warning, moved by a run under other k priors.
void testDivergence() {
  SweepData data;
  SamplerOptions flat = drawnKOptions();
  flat.kHyperprior.scale = HUGE_VAL;
  flat.numChains = 2;

  // chain 2 from k = Inf, where its leaves draw exactly 0
  auto fromInfiniteK = [&](auto& sampler) {
    Results none;
    sampler.run(0, 1, none);
    TestPeer::forestKAt(sampler.chain(1), 0) = HUGE_VAL;
    sampler.run(0, 1, none);
  };
  {
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, flat, rngs, 170);
    fromInfiniteK(*sampler);
    KDivergenceReport report = sampler->kDivergence();
    check(reportsChains(*sampler, {1}) && report.degreesOfFreedom == 1.5 &&
            report.priorRevision == 0,
          "divergence: only chain 2, from k = Inf under chi(1.5, Inf), is "
          "flagged, with its prior's df");
    check(std::isinf(TestPeer::forestK(sampler->chain(1))),
          "divergence: and its k stays where it was");

    // a finite scale on both chains: the next run clears the flag and moves
    // the revision, and a run under the same priors does not move it again
    for (size_t c = 0; c < 2; ++c)
      TestPeer::mutableKHyperpriorAt(sampler->chain(c), 0).scale = 2.0;
    Results none;
    sampler->run(0, 1, none);
    report = sampler->kDivergence();
    check(reportsChains(*sampler, {}) && report.priorRevision == 1,
          "divergence: a run under a finite scale clears the flag and moves "
          "the revision");
    sampler->run(0, 1, none);
    check(sampler->kDivergence().priorRevision == 1,
          "divergence: a run under the same priors leaves the revision");
    destroyRngs(rngs);
  }
  {
    // the linear leaf draws exactly 0 at k = Inf as well
    const std::size_t covariates[] = {0};
    SamplerOptions linear = flat;
    linear.leafCovariateColumns = covariates;
    linear.numLeafCovariates = 1;
    std::vector<ext_rng*> rngs;
    auto linearSampler = buildSampler<Sampler<LinearGaussianLeaf>>(
      data, data.y.data(), ResponseFamily::gaussian, linear, rngs, 176);
    fromInfiniteK(*linearSampler);
    check(reportsChains(*linearSampler, {1}),
          "divergence: only chain 2 is flagged on a linear leaf");
    destroyRngs(rngs);
  }
  {
    SamplerOptions finite = flat;
    finite.kHyperprior.scale = 2.0;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, finite, rngs, 171);
    fromInfiniteK(*sampler);
    check(reportsChains(*sampler, {}),
          "divergence: not under a finite scale from the same k");
    destroyRngs(rngs);
  }
  {
    SamplerOptions fixed = flat;
    fixed.updateK = false;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, fixed, rngs, 172);
    fromInfiniteK(*sampler);
    check(reportsChains(*sampler, {}),
          "divergence: not under a fixed k = Inf");
    destroyRngs(rngs);
  }
  {
    const std::int8_t directions[] = {1, 0, 0};
    SamplerOptions monotone = flat;
    monotone.monotoneDirections = directions;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<Sampler<MonotoneConstantGaussianLeaf>>(
      data, data.y.data(), ResponseFamily::gaussian, monotone, rngs, 173);
    fromInfiniteK(*sampler);
    check(reportsChains(*sampler, {}),
          "divergence: not on a monotone forest, whose k is held");
    destroyRngs(rngs);
  }
  {
    // a forest of no trees counts no leaf
    SamplerOptions empty = flat;
    empty.numTrees = 0;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, empty, rngs, 174);
    Results none;
    sampler->run(0, 2, none);
    check(reportsChains(*sampler, {}),
          "divergence: not on a forest of no trees");
    destroyRngs(rngs);
  }
  {
    // two forests sharing k: flagged where both sharers' leaves are 0, not
    // where one sharer's are not
    SamplerOptions options = drawnKOptions();
    AmplitudeSpec spec;
    spec.family = ResponseFamily::gaussian;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 5;
    spec.forests[1].forest.numTrees = 15;
    std::vector<ext_rng*> rngs = seededRngs(1, 175);
    ConstantLeafSampler sampler(data.x.data(), data.y.data(), SweepData::n,
                                SweepData::p, nullptr, nullptr, 1.0, 3.0,
                                0.37804942330213542, options, spec,
                                rngs.data());
    Results none;
    sampler.run(0, 1, none);
    Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
    std::size_t first = TestPeer::sharers(chain).front();
    TestPeer::mutableKHyperpriorAt(chain, first).scale = HUGE_VAL;
    for (size_t f = 0; f < 2; ++f) {
      TestPeer::kSumSquares(chain, f) = f == 0 ? 0.0 : 1.0;
      TestPeer::kNumLeaves(chain, f) = 4.0;
    }
    chain.clearKDivergence();
    TestPeer::drawSharedK(chain);
    bool oneNonzero = !chain.kDiverged();
    TestPeer::kSumSquares(chain, 1) = 0.0;
    TestPeer::drawSharedK(chain);
    check(oneNonzero,
          "divergence: not where one sharer's leaves are nonzero");
    check(chain.kDiverged(),
          "divergence: but where every sharer's leaves are 0");
    destroyRngs(rngs);
  }
  printf("ok: a chain's k flagged as grown without bound where it has no "
         "finite draw\n");
}

/// What a run of three kept draws leaves: the draws' sigma, training fits and
/// k, the chain's training totals, and the test rows' draws where stored or
/// shown.
struct PredictionRun {
  std::vector<double> sigma, train, k, totals, test, shownTest;
  bool sentinelKept = false;
};

struct TestCopy {
  std::vector<double>* out;
};
int copyTest(void* context, const DrawInfo* draw) {
  std::vector<double>& out = *static_cast<TestCopy*>(context)->out;
  if (draw->test != nullptr)
    out.insert(out.end(), draw->test,
               draw->test + draw->numTestObservations);
  return 0;
}

enum class TestRoute { none, stored, shown };

/// The sampler \p build makes, with test rows, two warm-up sweeps, then a NaN
/// written over its test predictions (and its variance surface's) and three
/// kept draws, the test rows stored, shown to an observer naming them, or
/// neither.
template <typename Build>
PredictionRun predictionRun(const SweepData& data, const Build& build,
                            bool hasVariance, TestRoute route) {
  std::vector<ext_rng*> rngs;
  auto sampler = build(rngs);
  sampler->setTestPredictors(data.xTest.data(), SweepData::nTest);
  Results none;
  sampler->run(0, 2, none);
  auto& chain = sampler->chain(0);
  TestPeer::forestTestTotals(chain, 0)[0] = nan;
  if (hasVariance) TestPeer::varianceTestSurface(chain)[0] = nan;

  const size_t numDraws = 3;
  PredictionRun run;
  run.sigma.assign(numDraws, 0.0);
  run.k.assign(numDraws, 0.0);
  run.train.assign(numDraws * SweepData::n, 0.0);
  Results results;
  results.sigma = hasVariance ? nullptr : run.sigma.data();
  results.k = run.k.data();
  results.trainingFits = run.train.data();
  std::vector<double> varianceTrain(hasVariance ? numDraws * SweepData::n : 0);
  std::vector<double> varianceTest(hasVariance ? numDraws * SweepData::nTest
                                               : 0);
  if (hasVariance) results.varianceFits = varianceTrain.data();
  if (route == TestRoute::stored) {
    run.test.assign(numDraws * SweepData::nTest, 0.0);
    results.testFits = run.test.data();
    if (hasVariance) results.varianceTestFits = varianceTest.data();
  }
  TestCopy copy{&run.shownTest};
  DrawHook hook;
  if (route == TestRoute::shown) hook = DrawHook{&copyTest, &copy, drawTest};
  sampler->run(0, numDraws, results, {}, {}, hook);
  run.totals = TestPeer::forestTotals(chain, 0);
  run.sentinelKept = std::isnan(TestPeer::forestTestTotals(chain, 0)[0]) &&
                     (!hasVariance ||
                      std::isnan(TestPeer::varianceTestSurface(chain)[0]));
  if (hasVariance) run.sigma = varianceTrain;
  destroyRngs(rngs);
  return run;
}

/// The test rows are predicted only for a draw that stores them or names them:
/// with neither, the values written over them stay, and every other draw is
/// bitwise the run's that stores them; an observer naming them sees the
/// stored run's.
template <typename Build>
void checkTestPredictions(const SweepData& data, const Build& build,
                          bool hasVariance, const char* name) {
  auto run = [&](TestRoute route) {
    return predictionRun(data, build, hasVariance, route);
  };
  const PredictionRun neither = run(TestRoute::none);
  const PredictionRun stored = run(TestRoute::stored);
  const PredictionRun shown = run(TestRoute::shown);
  std::string label = std::string("test predictions, ") + name + ": ";
  check(neither.sentinelKept && !stored.sentinelKept,
        (label + "unstored and unnamed test rows are not predicted").c_str());
  check(neither.sigma == stored.sigma && neither.train == stored.train &&
          neither.k == stored.k && neither.totals == stored.totals,
        (label + "and every other draw is the storing run's, bitwise")
          .c_str());
  check(shown.shownTest == stored.test && !shown.shownTest.empty(),
        (label + "an observer naming them sees the stored draws").c_str());
}

template <typename S>
void checkTestPredictions(const SweepData& data, const SamplerOptions& options,
                          unsigned seed, const char* name) {
  checkTestPredictions(
    data,
    [&](std::vector<ext_rng*>& rngs) {
      return buildSampler<S>(data, data.y.data(), ResponseFamily::gaussian,
                             options, rngs, seed);
    },
    options.numVarianceTrees > 0, name);
}

void testTestPredictions() {
  SweepData data;
  SamplerOptions drawn = drawnKOptions();
  checkTestPredictions<ConstantLeafSampler>(data, drawn, 180, "constant leaf");
  const std::int8_t directions[] = {1, 0, 0};
  SamplerOptions monotone = drawn;
  monotone.monotoneDirections = directions;
  checkTestPredictions<Sampler<MonotoneConstantGaussianLeaf>>(
    data, monotone, 181, "monotone leaf");
  const std::size_t covariates[] = {0};
  SamplerOptions linear = drawn;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  checkTestPredictions<Sampler<LinearGaussianLeaf>>(data, linear, 182,
                                                    "linear leaf");
  SamplerOptions variance = drawn;
  variance.numVarianceTrees = 3;
  checkTestPredictions<ConstantLeafSampler>(data, variance, 184,
                                            "variance forest");
  AmplitudeSpec spec;
  spec.mu.numTrees = 5;
  spec.tau.numTrees = 3;
  spec.z = data.z.data();
  std::vector<double> testArms(2 * SweepData::nTest);
  for (size_t i = 0; i < SweepData::nTest; ++i) testArms[2 * i + i % 2] = 1.0;
  checkTestPredictions(
    data,
    [&](std::vector<ext_rng*>& rngs) {
      rngs = seededRngs(1, 185);
      auto sampler = std::make_unique<ConstantLeafSampler>(
        data.x.data(), data.y.data(), SweepData::n, SweepData::p, nullptr,
        nullptr, 1.0, 3.0, 0.37804942330213542, drawn, spec, rngs.data());
      sampler->setTestBasis(1, testArms.data(), 2);
      return sampler;
    },
    false, "BCF");
  printf("ok: test rows predicted only for a draw that stores or names them\n");
}

/// The values a draw reports, each finite in the chain and not finite as
/// reported, are reported as their quantity: the training fits through the
/// response's scale (gaussian), an offset (probit), the amplitude blend (BCF)
/// and a category offset under the softmax (multinomial); sigma through its
/// scale; the variance surface through its scale. And a draw stores the fits
/// its sweep settled on.
void testReportedValues() {
  SweepData data;
  SamplerOptions drawn = drawnKOptions();
  const size_t row = SweepData::n / 2, n = SweepData::n;
  // the gaussian response is scaled by its range, which is above 1 here, so a
  // total of the largest double reports past it, and so do sigma and the
  // variance surface
  {
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, drawn, rngs, 150);
    Results none;
    sampler->run(0, 2, none);
    Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
    bool clean = reports(TestPeer::firstNonFinite(chain),
                         NonFiniteQuantity::none, 0);
    std::vector<double>& totals = TestPeer::forestTotals(chain, 0);
    double kept = totals[row];
    totals[row] = DBL_MAX;
    bool fits = reports(TestPeer::firstNonFinite(chain),
                        NonFiniteQuantity::fittedValues, 0);
    totals[row] = kept;
    double& sigma = TestPeer::sigma(chain);
    double keptSigma = sigma;
    sigma = DBL_MAX;
    bool sigmaReported =
      reports(TestPeer::firstNonFinite(chain), NonFiniteQuantity::sigma, 0);
    sigma = keptSigma;
    check(clean && fits,
          "sweep check, reported: a gaussian total finite only before its "
          "scale is reported as the fitted values");
    check(sigmaReported,
          "sweep check, reported: a sigma finite only before its scale is "
          "reported as sigma");
    check(reports(TestPeer::firstNonFinite(chain), NonFiniteQuantity::none, 0),
          "sweep check, reported: the gaussian chain reads clean once the "
          "values are put back");
    destroyRngs(rngs);
  }
  {
    SamplerOptions options = drawn;
    options.numVarianceTrees = 3;
    std::vector<ext_rng*> rngs;
    auto sampler = buildSampler<ConstantLeafSampler>(
      data, data.y.data(), ResponseFamily::gaussian, options, rngs, 151);
    Results none;
    sampler->run(0, 2, none);
    Chain<ConstantGaussianLeaf>& chain = sampler->chain(0);
    std::vector<double>& surface = TestPeer::varianceSurface(chain);
    double kept = surface[row];
    surface[row] = DBL_MAX;
    check(reports(TestPeer::firstNonFinite(chain),
                  NonFiniteQuantity::fittedVariances, 0),
          "sweep check, reported: a variance finite only before its scale is "
          "reported as the fitted variances");
    surface[row] = kept;
    check(reports(TestPeer::firstNonFinite(chain), NonFiniteQuantity::none, 0),
          "sweep check, reported: the variance chain reads clean once the "
          "value is put back");
    destroyRngs(rngs);
  }
  // a response near the largest double with an offset of 1e308 on every
  // other row reports fits past it from the first sweep; a burn-in run stores
  // no draw, so it stops there only if the check forms the fits it reads. The
  // sigma estimate is on the response's scale, so the totals stay finite
  {
    std::vector<double> y(n), offset(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
      y[i] = 1.7e308 * (0.9 + 0.1 * data.x[i]);
      if (i % 2 == 0) offset[i] = 1e308;
    }
    std::vector<ext_rng*> rngs = seededRngs(1, 156);
    ConstantLeafSampler sampler(data.x.data(), y.data(), n, SweepData::p,
                                nullptr, offset.data(),
                                ResponseFamily::gaussian, 1e306, 3.0,
                                0.37804942330213542, drawn, rngs.data());
    Results none;
    SweepReport error;
    bool threw = throwsNonFinite([&]() { sampler.run(5, 0, none); }, &error);
    check(threw && error.quantity == NonFiniteQuantity::fittedValues &&
            error.forest == 0 && error.sweep == 1,
          "sweep check, reported: a burn-in run whose fits overflow only "
          "with the offset stops at its first sweep, though it stores no "
          "draw");
    destroyRngs(rngs);
  }
  // probit reports its totals unscaled, so only the offset carries them past
  // the largest double
  {
    std::vector<double> offset(n, 0.0);
    offset[row] = 1e308;
    std::vector<ext_rng*> rngs = seededRngs(1, 152);
    ConstantLeafSampler sampler(data.x.data(), data.binary.data(), n,
                                SweepData::p, nullptr, offset.data(),
                                ResponseFamily::probit, 1.0, 3.0,
                                0.37804942330213542, drawn, rngs.data());
    Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
    bool clean = reports(TestPeer::firstNonFinite(chain),
                         NonFiniteQuantity::none, 0);
    TestPeer::forestTotals(chain, 0)[row] = 1e308;
    check(clean && reports(TestPeer::firstNonFinite(chain),
                           NonFiniteQuantity::fittedValues, 0),
          "sweep check, reported: a probit total and an offset each finite and "
          "past the largest double together are reported as the fitted "
          "values");
    destroyRngs(rngs);
  }
  // BCF: a mu amplitude and a mu total each finite, their product not
  {
    std::vector<ext_rng*> rngs = seededRngs(1, 153);
    AmplitudeSpec spec;
    spec.mu.numTrees = 5;
    spec.tau.numTrees = 3;
    spec.z = data.z.data();
    ConstantLeafSampler sampler(data.x.data(), data.y.data(), n, SweepData::p,
                                nullptr, nullptr, 1.0, 3.0,
                                0.37804942330213542, drawn, spec, rngs.data());
    Results none;
    sampler.run(0, 2, none);
    Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
    TestPeer::amplitudes(chain)[0] = 1e300;
    bool clean = reports(TestPeer::firstNonFinite(chain),
                         NonFiniteQuantity::none, 0);
    TestPeer::forestTotals(chain, 0)[row] = 1e10;
    check(clean && reports(TestPeer::firstNonFinite(chain),
                           NonFiniteQuantity::fittedValues, 0),
          "sweep check, reported: a BCF blend past the largest double from a "
          "finite amplitude and total is reported as the fitted values");
    destroyRngs(rngs);
  }
  // multinomial: a category offset and total each finite whose sum is not,
  // which the softmax turns into NaN
  {
    std::vector<double> offset(n * SweepData::K, 0.0);
    offset[row] = 1e308;
    std::vector<ext_rng*> rngs = seededRngs(1, 154);
    MultinomialSpec spec;
    spec.numCategories = SweepData::K;
    spec.counts = data.categoryCounts.data();
    spec.trials = data.trials.data();
    spec.offset = offset.data();
    spec.forest.numTrees = 5;
    Sampler<ConstantGaussianLeaf> sampler(data.x.data(), n, SweepData::p,
                                          drawn, spec, rngs.data());
    Chain<ConstantGaussianLeaf>& chain = sampler.chain(0);
    bool clean = reports(TestPeer::firstNonFinite(chain),
                         NonFiniteQuantity::none, 0);
    TestPeer::forestTotals(chain, 0)[row] = 1e308;
    check(clean && reports(TestPeer::firstNonFinite(chain),
                           NonFiniteQuantity::fittedValues, 0),
          "sweep check, reported: a multinomial category offset and total "
          "past the largest double together are reported as the fitted "
          "values");
    destroyRngs(rngs);
  }
  // a draw stores the fits its sweep settled on: BCF's blend under the
  // amplitudes drawn after the trees
  {
    std::vector<ext_rng*> rngs = seededRngs(1, 155);
    AmplitudeSpec spec;
    spec.mu.numTrees = 5;
    spec.tau.numTrees = 3;
    spec.z = data.z.data();
    ConstantLeafSampler sampler(data.x.data(), data.y.data(), n, SweepData::p,
                                nullptr, nullptr, 1.0, 3.0,
                                0.37804942330213542, drawn, spec, rngs.data());
    std::vector<double> train(2 * n);
    Results results;
    results.trainingFits = train.data();
    sampler.run(1, 2, results);
    std::vector<double> settled(n);
    bool formed = sampler.chain(0).fitsWithoutOffset(settled.data());
    check(formed && std::memcmp(train.data() + n, settled.data(),
                                n * sizeof(double)) == 0,
          "sweep check, reported: a BCF draw stores the fits its sweep "
          "settled on");
    destroyRngs(rngs);
  }
  printf("ok: the sweep check reads the values a draw reports\n");
}

/// A multinomial sweep whose draw the run drops does not form its
/// probabilities, and stops where one that keeps its draw does: at a total
/// that is not finite, at a category offset and total that are each finite and
/// together are not, and nowhere else. A draw kept after dropped sweeps
/// reports the probabilities of its own sweep.
void testDroppedMultinomialSweeps() {
  SweepData data;
  const size_t n = SweepData::n, K = SweepData::K, row = n / 2;
  const SamplerOptions drawn = drawnKOptions();
  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<ext_rng*> rngs;
  auto build = [&](const double* offset) {
    rngs = seededRngs(1, 156);
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = data.categoryCounts.data();
    spec.trials = data.trials.data();
    spec.offset = offset;
    spec.forest.numTrees = 5;
    return std::make_unique<S>(data.x.data(), n, SweepData::p, drawn, spec,
                               rngs.data());
  };

  for (bool kept : {true, false}) {
    const char* how = kept ? "a sweep that keeps its draw"
                           : "a sweep that drops its draw";
    for (double offsetAtRow : {0.0, 1e308}) {
      std::vector<double> offset(n * K, 0.0);
      offset[row] = offsetAtRow;
      auto sampler = build(offsetAtRow == 0.0 ? nullptr : offset.data());
      auto& chain = sampler->chain(0);
      auto stops = [&](double total, SweepReport* error) {
        TestPeer::forestTotals(chain, 0)[row] = total;
        return throwsNonFinite(
          [&]() { TestPeer::checkSweep(chain, 0, 9, kept); }, error);
      };
      SweepReport error;
      check(!stops(0.5, &error),
            (std::string("sweep check, multinomial: ") + how +
             " and finite fits run on").c_str());
      const bool atSum = stops(1e308, &error);
      check(atSum == (offsetAtRow != 0.0) &&
              (!atSum || (error.quantity == NonFiniteQuantity::fittedValues &&
                          error.sweep == 9)),
            (std::string("sweep check, multinomial: ") + how +
             " stops where an offset takes a finite total past the largest "
             "double, and not without one").c_str());
      check(stops(-HUGE_VAL, &error) &&
              error.quantity == NonFiniteQuantity::fittedValues &&
              error.forest == 0,
            (std::string("sweep check, multinomial: ") + how +
             " stops at a total that is not finite").c_str());
      sampler.reset();
      destroyRngs(rngs);
    }
  }

  // every sweep kept, against the third of each three kept
  constexpr size_t numDraws = 4, numThin = 3;
  std::vector<double> every(n * K * numDraws * numThin), third(n * K * numDraws);
  for (size_t thin : {size_t{1}, numThin}) {
    auto sampler = build(nullptr);
    Results results;
    results.numReportedLocations = K;
    results.trainingFits = thin == 1 ? every.data() : third.data();
    sampler->setNumThin(thin);
    sampler->run(2 * numThin / thin, numDraws * numThin / thin, results);
    sampler.reset();
    destroyRngs(rngs);
  }
  bool same = true;
  for (size_t d = 0; d < numDraws; ++d)
    same = same &&
      std::memcmp(third.data() + d * n * K,
                  every.data() + ((d + 1) * numThin - 1) * n * K,
                  n * K * sizeof(double)) == 0;
  check(same, "sweep check, multinomial: a kept draw reports its own sweep's "
              "probabilities");
  printf("ok: the sweep check of a multinomial sweep whose draw is dropped\n");
}

/// A linear leaf whose draw rounding sets (LinearGaussianLeaf::isSetByRounding)
/// stops the run at its sweep, naming the linear leaves and k: three rows and
/// three leaf covariates, so every leaf has fewer rows than coefficients, at a
/// fixed k of 1e-20 the first sweep's draws are set by rounding and at 1e-10
/// none is. The report is the sweep's own, cleared at the next sweep, and is
/// looked for ahead of the values the check reads, as their cause; a drawn k
/// is named as drawn.
void testLinearLeafRounding() {
  const size_t n = 3, p = 3;
  const std::vector<double> x = {0.2, 0.9, 0.5, 0.7, 0.1, 0.4, 0.3, 0.6, 0.8};
  const std::vector<double> y = {0.4, -0.3, 1.1};
  const std::size_t covariates[] = {0, 1, 2};
  auto build = [&](double k, bool drawK, std::vector<ext_rng*>& rngs,
                   unsigned seed) {
    SamplerOptions options = drawnKOptions();
    options.leafCovariateColumns = covariates;
    options.numLeafCovariates = 3;
    options.updateK = drawK;
    options.k = k;
    options.kHyperprior.scale = k;
    rngs = seededRngs(1, seed);
    return std::make_unique<Sampler<LinearGaussianLeaf>>(
      x.data(), y.data(), n, p, nullptr, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, rngs.data());
  };
  Results none;
  {
    std::vector<ext_rng*> rngs;
    auto sampler = build(1e-20, false, rngs, 160);
    SweepReport error;
    bool threw = throwsNonFinite([&]() { sampler->run(0, 3, none); }, &error);
    check(threw && error.quantity == NonFiniteQuantity::linearLeaves &&
            error.chainIndex == 0 && error.sweep == 1 && !error.grow &&
            error.forest == 0,
          "sweep check: a linear leaf rounding sets stops the run at its "
          "sweep, naming the linear leaves");
    check(std::string(error.what()) ==
            "the fit stopped at chain 1, sweep 1: k is too small for the "
            "linear leaves to be computed accurately (k = 1e-20, fixed). A "
            "very large response or offset can cause this. So can a very "
            "small k.",
          "sweep check: the linear leaves' message names the cause and k");

    Chain<LinearGaussianLeaf>& chain = sampler->chain(0);
    TestPeer::forestTotals(chain, 0)[0] = nan;
    check(throwsNonFinite([&]() { TestPeer::checkSweep(chain, 0, 9); },
                          &error) &&
            error.quantity == NonFiniteQuantity::linearLeaves,
          "sweep check: linear leaves are named ahead of a value not finite");
    TestPeer::rebuildTotalFits(chain);

    TestPeer::forestK(chain) = 2.0;
    check(!throwsNonFinite([&]() { sampler->run(0, 3, none); }),
          "sweep check: a sweep's linear-leaf report is cleared at the next "
          "sweep");
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs;
    auto sampler = build(1e-10, false, rngs, 161);
    check(!throwsNonFinite([&]() { sampler->run(0, 5, none); }),
          "sweep check: the same leaves at a fixed k of 1e-10 run");
    destroyRngs(rngs);
  }
  {
    std::vector<ext_rng*> rngs;
    auto sampler = build(1e-20, true, rngs, 162);
    SweepReport error;
    bool threw = throwsNonFinite([&]() { sampler->run(0, 3, none); }, &error);
    std::string what = error.what();
    check(threw && error.quantity == NonFiniteQuantity::linearLeaves &&
            what.rfind("the fit stopped at chain 1, sweep ", 0) == 0 &&
            what.find(": k is too small for the linear leaves to be computed "
                      "accurately (k = ") != std::string::npos &&
            what.find(", fixed)") == std::string::npos &&
            what.find("). A very large response or offset can cause this. "
                      "So can a very small scale in k's prior.") !=
              std::string::npos,
          "sweep check: under a k prior the linear leaves' message reads k "
          "as drawn");
    destroyRngs(rngs);
  }
  printf("ok: a linear leaf rounding sets stops the run, naming the cause\n");
}

/// The exception names a failure: a quantity of none is refused.
void testRefusesNone() {
  bool refused = false;
  try {
    static_cast<void>(
      NonFiniteSweep(0, 1, false, NonFiniteQuantity::none, 0, {2.0}, true));
  } catch (const std::invalid_argument&) {
    refused = true;
  }
  check(refused, "sweep check: an exception naming no quantity is refused");
  printf("ok: a NonFiniteSweep names the quantity it found\n");
}

}  // namespace

void runSweepCheckTests() {
  testDetection();
  testSharedStatistic();
  testReportedValues();
  testDroppedMultinomialSweeps();
  testRunStops();
  testPlacedFailure();
  testGrowSweeps();
  testDivergence();
  testTestPredictions();
  testLinearLeafRounding();
  testRefusesNone();
}
