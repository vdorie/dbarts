// The sweep whose rows of large totals make the draws of its trees one block,
// kept or refused (GammaRowSet, Chain's TreeBlock). A refusal is rare at the
// shipped settings, so most of this runs with worse normals (excess).
//
// A sweep is held to a twin: a sampler built alike, so with the same draws,
// that is taken through the sweep's steps ahead of the trees by hand. What it
// holds is what a refused sweep must go back to. Each case owns its generators.

#include "common.hpp"

#include <array>
#include <numeric>

namespace {

constexpr std::size_t n = 90, p = 3;

/// What a sampler here is built with. The defaults give rows that all take
/// gamma latents, their normals so far off that many sweeps are refused.
struct Setting {
  ResponseFamily family = ResponseFamily::nbinom;
  std::size_t numTrees = 3;
  bool drawsK = false;
  bool useDart = false;
  LevelGibbsMode levelGibbs = LevelGibbsMode::automatic;
  double shape = 300.0; ///< the negative binomial's r
  GammaRowTestSettings rows{.leastTotal = 1.0, .excess = 0.07};
};

struct Data {
  std::vector<double> x, counts, successes, trials, weights, mask;
  Data() : x(n * p), counts(n), successes(n), trials(n), weights(n, 1.0),
           mask(n, 1.0) {
    for (std::size_t i = 0; i < n; ++i) {
      const double u = static_cast<double>(i) / static_cast<double>(n);
      x[i] = u;
      x[n + i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
      x[2 * n + i] = static_cast<double>(i % 5);
      counts[i] = std::floor(
        400.0 * std::exp(0.4 * std::sin(6.0 * u) + (x[n + i] > 0.5 ? 0.3 : 0)));
      trials[i] = static_cast<double>(500 + (i * 13) % 200);
      successes[i] = std::floor(trials[i] * (0.3 + 0.3 * u));
    }
  }
};

template <typename L>
constexpr const char* nameOf() {
  if constexpr (std::is_same_v<L, LinearGaussianLeaf>) return "linear leaf";
  else if constexpr (std::is_same_v<L, MonotoneConstantGaussianLeaf>)
    return "monotone leaf";
  else return "constant leaf";
}

/// A sampler with the generator it draws from.
template <typename L>
struct Built {
  ext_rng* rng;
  std::unique_ptr<Sampler<L>> sampler;

  Built(const Data& data, const Setting& setting, std::uint32_t seed)
    : rng(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL)) {
    ext_rng_setSeed(rng, seed);
    static const std::size_t covariates[] = {0};
    static const std::int8_t directions[] = {1, 0, 0};
    SamplerOptions options;
    options.numTrees = setting.numTrees;
    options.updateK = setting.drawsK;
    options.useDart = setting.useDart;
    options.levelGibbs = setting.levelGibbs;
    const bool isBinomial = setting.family == ResponseFamily::logistic;
    if (isBinomial) options.trials = data.trials.data();
    else options.shape = setting.shape;
    if constexpr (std::is_same_v<L, LinearGaussianLeaf>) {
      options.leafCovariateColumns = covariates;
      options.numLeafCovariates = 1;
    }
    if constexpr (std::is_same_v<L, MonotoneConstantGaussianLeaf>) {
      options.monotoneDirections = directions;
      options.birthOrDeathProbability = 1.0;
      options.changeProbability = options.swapProbability = 0.0;
    }
    options.activeRows = data.mask.data();
    sampler = std::make_unique<Sampler<L>>(
      data.x.data(), isBinomial ? data.successes.data() : data.counts.data(),
      n, p, data.weights.data(), nullptr, setting.family, 1.0, 3.0, 1.0,
      options, &rng);
    sampler->setGammaRowTestSettings(setting.rows);
  }
  ~Built() {
    sampler.reset();
    ext_rng_destroy(rng);
  }
  Built(const Built&) = delete;
  Built& operator=(const Built&) = delete;

  Chain<L>& chain() { return sampler->chain(0); }
  void sweep(std::size_t numSweeps = 1) {
    Results none;
    sampler->run(numSweeps, 0, none);
  }
  std::uint64_t refused() { return sampler->gammaBlockCounts(0).refused; }
};

/// All that the draws of the trees write, and k's sums apart.
struct Forest0 {
  std::vector<std::vector<FlatNode>> trees;
  std::vector<std::vector<double>> leaves;
  std::vector<std::vector<std::int32_t>> leafOf;
  std::vector<double> treeFits, totalFits;

  template <typename L>
  explicit Forest0(Built<L>& from) {
    auto& chain = from.chain();
    std::vector<std::uint32_t> counts;
    for (std::size_t t = 0; t < chain.numTrees(); ++t) {
      trees.emplace_back();
      from.sampler->flattenTree(0, t, trees.back(), counts);
      if constexpr (std::is_same_v<L, LinearGaussianLeaf>)
        leaves.push_back(TestPeer::forestParamsByTree(chain, 0, t));
      else leaves.push_back(TestPeer::forestMuByTree(chain, 0, t));
      leafOf.push_back(TestPeer::leafOfRows(chain, 0, t));
    }
    treeFits = TestPeer::treeFits(chain);
    totalFits = TestPeer::totalFitsInForest(chain, 0);
  }

  bool operator==(const Forest0& other) const {
    if (trees.size() != other.trees.size()) return false;
    for (std::size_t t = 0; t < trees.size(); ++t) {
      if (trees[t].size() != other.trees[t].size()) return false;
      for (std::size_t i = 0; i < trees[t].size(); ++i)
        if (trees[t][i].variable != other.trees[t][i].variable ||
            trees[t][i].mask != other.trees[t][i].mask ||
            trees[t][i].flags != other.trees[t][i].flags)
          return false;
      if (!sameBits(leaves[t], other.leaves[t])) return false;
    }
    return leafOf == other.leafOf && sameBits(treeFits, other.treeFits) &&
           sameBits(totalFits, other.totalFits);
  }
};

/// The largest distance of forest 0's total from the sum of its trees' fits,
/// and of its running residual from the response less every tree's fits but
/// those of \p last, the tree the sweep drew last.
template <typename L>
double errorOfTheSums(Built<L>& built, std::size_t last) {
  auto& chain = built.chain();
  const std::vector<double> fits = TestPeer::treeFits(chain);
  const std::vector<double>& total = TestPeer::totalFitsInForest(chain, 0);
  const std::vector<double>& residual = TestPeer::residual(chain);
  const double* y = TestPeer::workingResponse(chain);
  double worst = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    double sum = 0.0, others = 0.0;
    for (std::size_t t = 0; t < chain.numTrees(); ++t) {
      sum += fits[t * n + i];
      if (t != last) others += fits[t * n + i];
    }
    worst = std::max({worst, std::fabs(total[i] - sum),
                      std::fabs(residual[i] - (y[i] - others))});
  }
  return worst;
}

/// The set's decisions against ones made from GammaRows by hand on a generator
/// at the same place: one coin for all the rows, one uniform a decision. The
/// second block of a round begins at the fits that the first left, and one of
/// its rows has weight 0.
void testDecision() {
  GammaRows rule;
  GammaRowSet set;
  const GammaRowTestSettings settings{.leastTotal = 1.0, .excess = 1.0};
  rule.setTestSettings(settings);
  set.setTestSettings(settings);
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 71u);

  // rows 1, 2 and 4 of the data; the others are not in the set
  const std::array<std::size_t, 3> index = {1, 2, 4};
  const std::array<double, 3> anchor = {0.0, 1.5, -0.7};
  const std::array<RowTotals, 3> totals = {RowTotals::ofCount(40.0, 9.0),
                                           RowTotals::ofCount(3.0, 200.0),
                                           RowTotals::ofTrials(70.0, 1000.0)};
  const double noNumber = std::numeric_limits<double>::quiet_NaN();
  long kept = 0, refused = 0;
  bool agree = true, sameStream = true;
  for (int round = 0; round < 2000; ++round) {
    ext_rng* twin = cloneRng(rng);
    std::vector<double> fits(6, noNumber), proposed(6, noNumber);
    std::vector<double> weights(6, noNumber);
    std::array<GammaLatent, 3> latents;
    set.clear();
    const double longest = GammaRows::drawLongestMove(twin);
    for (std::size_t j = 0; j < index.size(); ++j) {
      const std::size_t i = index[j];
      fits[i] = std::log(totals[j].ownOdds) - anchor[j] +
                0.1 * static_cast<double>(round % 5 - 2);
      const double overall = 0.3;
      const GammaRowDraw mine = rule.draw(
        totals[j], overall, longest, fits[i] + anchor[j], twin, latents[j]);
      const GammaRowDraw drawn =
        set.draw(i, totals[j], overall, anchor[j], fits[i], rng);
      agree = agree && drawn.weight == mine.weight &&
              std::fabs(drawn.response + anchor[j] - mine.response) < 1e-12;
      weights[i] = drawn.weight;
      proposed[i] = drawn.response + ext_rng_simulateStandardNormal(rng) /
                                       std::sqrt(drawn.weight);
      (void) ext_rng_simulateStandardNormal(twin);
    }
    for (int block = 0; block < 2; ++block) {
      double ratio = 0.0;
      for (std::size_t j = 0; j < index.size(); ++j) {
        const std::size_t i = index[j];
        if (block == 1) {
          proposed[i] = fits[i] + 0.2 * ext_rng_simulateStandardNormal(rng);
          (void) ext_rng_simulateStandardNormal(twin);
          weights[i] = static_cast<double>(j);
        }
        if (weights[i] != 0.0)
          ratio += rule.logRatio(latents[j], proposed[i] + anchor[j]) -
                   rule.logRatio(latents[j], fits[i] + anchor[j]);
      }
      const bool isKept = set.keepsBlock(proposed.data(), weights.data(), rng);
      agree = agree && isKept == (std::log(ext_rng_simulateContinuousUniform(
                                    twin)) < ratio);
      ++(isKept ? kept : refused);
      if (isKept) fits = proposed;
    }
    sameStream = sameStream && rngStreamsAgree(rng, twin, 2);
    ext_rng_destroy(twin);
  }
  check(agree && kept > 400 && refused > 400,
        "gamma block: a set keeps what its rows' ratios say");
  check(sameStream, "gamma block: a set throws one coin and one uniform");
  check(set.counts().blocks == 4000 &&
          set.counts().refused == static_cast<std::uint64_t>(refused),
        "gamma block: a set counts its blocks and its refusals");

  std::vector<double> none(6, noNumber);
  const std::vector<double> ones(6, 1.0);
  check(!set.keepsBlock(none.data(), ones.data(), rng),
        "gamma block: a ratio that is no number refuses");
  const std::vector<double> first = {1.0, 0.0, 1.0}, second = {1.0, 1.0, 0.5};
  const std::vector<const double*> forests = {first.data(), nullptr,
                                              second.data()};
  set.setForestWeights(&forests);
  check(set.takes(0, 1.0) && set.takes(1, 1.0) && !set.takes(2, 1.0) &&
          !set.takes(0, 0.5),
        "gamma block: a set takes no row that a forest weighs otherwise than "
        "by 0 or 1");
  ext_rng_destroy(rng);
  printf("ok: gamma block, the decision (%ld kept, %ld refused)\n", kept,
         refused);
}

/// Both sweeps of three trees leave the total and the residual the trees'.
template <typename L>
void testSums() {
  const Data data;
  Setting setting;
  setting.rows.excess = 0.0;
  double worst[2] = {0.0, 0.0};
  std::size_t sweeps[2] = {0, 0};
  bool inOrder = true;
  Built<L> built(data, setting, 81u);
  built.sweep();
  for (int round = 0; round < 120; ++round) {
    const bool backward = round % 2 == 0;
    TestPeer::sweepDirection(built.chain()) =
      backward ? SweepDirection::backward : SweepDirection::forward;
    const std::uint64_t refusedBefore = built.refused();
    built.sweep();
    inOrder = inOrder && TestPeer::monotoneLeavesInOrder(built.chain());
    if (built.refused() != refusedBefore) continue;
    ++sweeps[backward];
    worst[backward] = std::max(
      worst[backward], errorOfTheSums(built, backward ? 0 : 2));
  }
  check(sweeps[0] > 40 && sweeps[1] > 40,
        "gamma block: sweeps of both directions are kept");
  check(worst[0] < 1e-9 && worst[1] < 1e-9,
        "gamma block: after a sweep of either direction the total is the "
        "trees' and the residual is the last tree's");
  check(inOrder, "gamma block: a backward sweep keeps a monotone tree's order");
  printf("ok: gamma block, sums under the %s (%.1e, %.1e)\n", nameOf<L>(),
         worst[0], worst[1]);
}

/// Leaves drawn at once given their tree: a backward sweep is the forward one
/// of the forest with its trees in the reverse order, on the same draws.
template <typename L>
void testMirror() {
  const Data data;
  Setting setting;
  setting.drawsK = true;
  setting.useDart = true;
  bool same = true;
  std::uint64_t refused = 0, moved = 0;
  for (std::uint32_t seed = 91; seed < 97; ++seed) {
    Built<L> built(data, setting, seed), mirror(data, setting, seed);
    built.sweep(20);
    SamplerStateData state;
    built.sampler->getState(state);
    check(built.sampler->setState(state, nullptr),
          "gamma block: a state goes back in");
    ForestStateData& forest = state.chains[0].forests[0];
    std::reverse(forest.trees.begin(), forest.trees.end());
    std::reverse(forest.treeParams.begin(), forest.treeParams.end());
    std::reverse(forest.treeMasks.begin(), forest.treeMasks.end());
    check(mirror.sampler->setState(state, nullptr),
          "gamma block: a state with its trees reversed goes in");
    TestPeer::sweepDirection(built.chain()) = SweepDirection::backward;
    TestPeer::sweepDirection(mirror.chain()) = SweepDirection::forward;
    const Forest0 start(built);
    const std::uint64_t before = built.refused();
    for (int s = 0; s < 8; ++s) {
      built.sweep();
      mirror.sweep();
      const Forest0 mine(built), other(mirror);
      const std::size_t numTrees = mine.trees.size();
      for (std::size_t t = 0; t < numTrees; ++t) {
        const auto& a = mine.trees[t];
        const auto& b = other.trees[numTrees - 1 - t];
        same = same && a.size() == b.size() &&
               mine.leafOf[t] == other.leafOf[numTrees - 1 - t];
        for (std::size_t i = 0; same && i < n; ++i)
          same = std::fabs(mine.treeFits[t * n + i] -
                           other.treeFits[(numTrees - 1 - t) * n + i]) < 1e-8;
      }
      same = same && std::fabs(TestPeer::forestK(built.chain()) -
                               TestPeer::forestK(mirror.chain())) < 1e-8;
    }
    refused += built.refused() - before;
    same = same && built.refused() - before == mirror.refused();
    if (!(Forest0(built) == start)) ++moved;
  }
  check(same && moved == 6 && refused > 5,
        "gamma block: a backward sweep is the forward one of the trees "
        "reversed");
  printf("ok: gamma block, a backward sweep under the %s (%lu refused)\n",
         nameOf<L>(), static_cast<unsigned long>(refused));
}

/// Takes \p twin through the steps of a sweep ahead of its trees.
template <typename L>
void stepAheadOfTheTrees(Built<L>& twin, const Setting& setting) {
  TestPeer::drawAugmentation(twin.chain());
  if (setting.levelGibbs == LevelGibbsMode::on)
    TestPeer::drawForestLevelShift(twin.chain(), 0);
}

/// k's sums over the leaves the forest holds.
template <typename L>
std::pair<double, double> kStatisticOf(Built<L>& built) {
  auto& chain = built.chain();
  std::pair<double, double> sums{0.0, 0.0};
  for (std::size_t t = 0; t < chain.numTrees(); ++t) {
    std::vector<std::int32_t> bottoms;
    chain.tree(t).fillBottom(0, bottoms);
    for (std::int32_t leaf : bottoms) {
      const std::size_t at = static_cast<std::size_t>(leaf);
      if constexpr (std::is_same_v<L, LinearGaussianLeaf>) {
        const std::vector<double>& params =
          TestPeer::forestParamsByTree(chain, 0, t);
        for (std::size_t j = 2 * at; j < 2 * at + 2; ++j)
          sums.first += params[j] * params[j];
        sums.second += 2.0;
      } else {
        const double mu = TestPeer::forestMuByTree(chain, 0, t)[at];
        sums.first += mu * mu;
        sums.second += 1.0;
      }
    }
  }
  return sums;
}

/// A refused sweep leaves the forest as the steps ahead of the trees did, bit
/// for bit, turns the direction and only the direction, does not put the
/// generator back, and takes k's sums and DART's counts over what stands.
template <typename L>
void testRefusal(ResponseFamily family, double excess) {
  const Data data;
  Setting setting;
  setting.rows.excess = excess;
  setting.family = family;
  setting.useDart = true;
  setting.drawsK = !std::is_same_v<L, MonotoneConstantGaussianLeaf>;
  setting.levelGibbs = LevelGibbsMode::on;
  std::size_t refusals = 0, kept = 0, moved = 0;
  bool restored = true, drawnOn = true, summed = true, turned = true,
       tallied = true;
  for (std::uint32_t seed = 101; seed < 141; ++seed) {
    Built<L> built(data, setting, seed), twin(data, setting, seed);
    const std::size_t numBefore = 40 + seed % 7;
    built.sweep(numBefore);
    twin.sweep(numBefore);
    const SweepDirection before = TestPeer::sweepDirection(built.chain());
    const std::uint64_t refusedBefore = built.refused();
    built.sweep();
    stepAheadOfTheTrees(twin, setting);
    const bool isRefused = built.refused() != refusedBefore;
    ++(isRefused ? refusals : kept);
    const Forest0 mine(built), start(twin);
    if (isRefused) {
      restored = restored && mine == start;
      drawnOn = drawnOn && !rngStreamsAgree(built.rng, twin.rng, 1);
    } else if (!(mine == start)) {
      ++moved;
    }
    turned = turned && before != SweepDirection::undrawn &&
             (TestPeer::sweepDirection(built.chain()) != before) == isRefused;
    if (setting.drawsK) {
      const auto held = TestPeer::kStatistic(built.chain(), 0);
      const auto fresh = kStatisticOf(built);
      summed = summed && held.second == fresh.second &&
               std::fabs(held.first - fresh.first) <= 1e-12 * fresh.first;
    }
    DartSplits fresh;
    std::vector<Tree> trees;
    for (std::size_t t = 0; t < built.chain().numTrees(); ++t)
      trees.push_back(built.chain().tree(t));
    fresh.tally(built.sampler->data(), trees);
    const DartSplits& counted = TestPeer::dartSplits(built.chain());
    tallied = tallied && counted.counts == fresh.counts &&
              counted.columns == fresh.columns &&
              counted.groups.size() == fresh.groups.size() &&
              counted.unavailable == fresh.unavailable;
    // the sweeps after go on from what stands
    built.sweep(3);
    restored = restored && TestPeer::treesRouteTheirRows(built.chain());
  }
  check(refusals > 8 && kept > 8 && moved == kept,
        "gamma block: some sweeps are refused and the others move");
  check(restored, "gamma block: a refused sweep leaves the forest as the steps "
                  "ahead of its trees did");
  check(drawnOn, "gamma block: a refusal does not put the generator back");
  check(turned, "gamma block: a refusal, and nothing else, turns the sweep");
  check(summed, "gamma block: k's sums are over the leaves that stand");
  check(tallied, "gamma block: DART counts the trees that stand");
  printf("ok: gamma block, refusals under the %s (%zu of 40)\n", nameOf<L>(),
         refusals);
}

/// A sweep cut short in a monotone tree's order count, by a stop or a failed
/// allocation, leaves the forest and its direction as the block found them.
void testCutShort() {
  const Data data;
  Setting setting;
  setting.numTrees = 10;
  MonotoneCountHooks& hooks = monotoneCountHooks();
  hooks.pollInterval.store(1);
  std::size_t cut[2] = {0, 0};
  bool restored = true, held = true, goesOn = true;
  for (std::uint32_t seed = 201; seed < 321; ++seed) {
    const bool byStop = seed % 2 == 0;
    const SweepDirection direction = seed % 4 < 2 ? SweepDirection::forward
                                                  : SweepDirection::backward;
    Built<MonotoneConstantGaussianLeaf> built(data, setting, seed),
      twin(data, setting, seed);
    built.sweep(20);
    twin.sweep(20);
    TestPeer::sweepDirection(built.chain()) = direction;
    const std::uint64_t blocks = built.sampler->gammaBlockCounts(0).blocks;
    // the sweep polls ahead of its trees; the count polls after that are of
    // the first trees that move and, further on, of the later ones
    const int stopAt = 2 + static_cast<int>(seed % 5);
    int calls = 0;
    std::function<bool()> cancel = [&] { return ++calls >= stopAt; };
    bool wasCut = false;
    Results none;
    if (byStop) {
      wasCut = built.chain().run(1, 0, none, nullptr, 0, &cancel);
    } else {
      hooks.failNextCount.store(true);
      try {
        built.sweep();
      } catch (const std::bad_alloc&) {
        wasCut = true;
      }
      hooks.failNextCount.store(false);
    }
    // a stop between the sweep and its first count is not one of these
    if (!wasCut || built.sampler->gammaBlockCounts(0).blocks != blocks)
      continue;
    ++cut[byStop];
    stepAheadOfTheTrees(twin, setting);
    // either way out sums the trees anew
    TestPeer::rebuildTotalFits(twin.chain());
    restored = restored && Forest0(built) == Forest0(twin);
    held = held && TestPeer::sweepDirection(built.chain()) == direction;
    built.sweep(3);
    goesOn = goesOn && TestPeer::treesRouteTheirRows(built.chain()) &&
             TestPeer::monotoneLeavesInOrder(built.chain());
  }
  hooks.pollInterval.store(std::size_t(1) << 16);
  check(cut[0] > 3 && cut[1] > 3,
        "gamma block: sweeps are stopped and fail in a count");
  check(restored, "gamma block: a sweep cut short in a count leaves the forest "
                  "as its block found it");
  check(held, "gamma block: a sweep cut short does not turn");
  check(goesOn, "gamma block: the sweeps after one cut short are whole");
  printf("ok: gamma block, sweeps cut short (%zu failed, %zu stopped)\n",
         cut[0], cut[1]);
}

/// A row out of the likelihood, masked or of weight 0, is not in the ratio:
/// what it holds changes no draw.
void testRowsOut() {
  Data data, other;
  for (std::size_t i = 0; i < n; i += 4) {
    if (i % 8 == 0) data.weights[i] = 0.0;
    else data.mask[i] = 0.0;
  }
  other.weights = data.weights;
  other.mask = data.mask;
  for (std::size_t i = 0; i < n; i += 4)
    other.successes[i] = i % 3 == 0 ? 0.0 : other.trials[i];
  Setting setting;
  setting.family = ResponseFamily::logistic;
  setting.rows.excess = 0.3;
  Built<ConstantGaussianLeaf> built(data, setting, 301u),
    twin(other, setting, 301u);
  built.sweep(60);
  twin.sweep(60);
  // a total is formed from the response, so at a row out it differs in rounding
  Forest0 mine(built);
  const Forest0 its(twin);
  mine.totalFits = its.totalFits;
  check(built.refused() > 5 && built.refused() == twin.refused() &&
          mine == its &&
          rngStreamsAgree(built.rng, twin.rng, 1),
        "gamma block: a row out of the likelihood is not in the ratio");

  // a row that has gone out since the last sweep is read as the others are
  const Data all;
  Built<ConstantGaussianLeaf> later(all, setting, 302u),
    whole(all, setting, 302u);
  later.sweep(5);
  whole.sweep(5);
  later.sampler->setActiveRows(data.mask.data());
  const double* read = later.sampler->latents(0);
  check(std::equal(read, read + n, whole.sampler->latents(0)),
        "gamma block: a row out has its latent drawn by a read");
  printf("ok: gamma block, rows out of the likelihood\n");
}

/// A row whose total falls under the least takes a Polya-Gamma latent, and
/// its first is drawn afresh: the number it held is no latent to step from.
void testRowsBelow() {
  const Data data;
  Setting setting;
  setting.shape = 500.0;
  setting.rows = {.leastTotal = 1000.0, .excess = 0.0};
  Built<ConstantGaussianLeaf> built(data, setting, 311u);
  built.sampler->setLatentMethod(LatentMethod::step);
  built.sampler->setFreshLatentsAfterChange(false);
  built.sweep(5);
  std::size_t numLarge = 0;
  for (double y : data.counts) numLarge += y + 500.0 >= 1000.0 ? 1 : 0;
  auto steps = [&] { return built.sampler->latentStepCounts(0).steps; };
  const std::uint64_t mixed = steps();
  const std::uint64_t blocks = built.sampler->gammaBlockCounts(0).blocks;
  check(built.sampler->setNegativeBinomialShape(100.0),
        "gamma block: the shape goes in");
  built.sweep();
  const std::uint64_t atOnce = steps() - mixed;
  built.sweep();
  const std::uint64_t after = steps() - mixed - atOnce;
  std::size_t stillLarge = 0;
  for (double y : data.counts) stillLarge += y + 100.0 >= 1000.0 ? 1 : 0;
  check(numLarge > 10 && numLarge < n - 10 && stillLarge == 0 && blocks == 5 &&
          built.sampler->gammaBlockCounts(0).blocks == blocks,
        "gamma block: some rows are large, then none is and no sweep is a "
        "block");
  check(mixed > 0 && atOnce == 0 && after == n,
        "gamma block: a row back under the least total is drawn afresh");
  // the same where nothing marked the rows, only the least total having moved
  Built<ConstantGaussianLeaf> unmarked(data, setting, 312u);
  unmarked.sampler->setLatentMethod(LatentMethod::step);
  unmarked.sweep(5);
  unmarked.sampler->setGammaRowTestSettings({.leastTotal = HUGE_VAL});
  unmarked.sweep();
  const double* latents = unmarked.sampler->latents(0);
  check(std::all_of(latents, latents + n,
                    [](double omega) { return omega > 0.0; }),
        "gamma block: a row that holds no latent has one drawn, marked or not");
  printf("ok: gamma block, rows back under the least total\n");
}

/// What a sampler of \p setting says of its rows' normal in the fit: how far
/// the log-odds are above the fit, its shape and its kappa.
struct RowFacts {
  std::vector<double> anchor, shape, kappa;

  RowFacts(const Data& data, const Setting& setting,
           const SamplerStateData& state)
    : anchor(n), shape(n), kappa(n) {
    const bool isBinomial = setting.family == ResponseFamily::logistic;
    for (std::size_t i = 0; i < n; ++i) {
      shape[i] = isBinomial ? data.trials[i] : data.counts[i] + setting.shape;
      kappa[i] = isBinomial ? data.successes[i] - 0.5 * data.trials[i]
                            : 0.5 * (data.counts[i] - setting.shape);
      anchor[i] =
        isBinomial ? 0.0 : state.chains[0].fitMin - std::log(setting.shape);
    }
  }
};

/// A row of a large total has no latent from the sweep, and a read draws it
/// one: PG(N, psi) at the fit that the sweep ended at, by numbers that are not
/// the chain's, kept until the next sweep.
void testRead(ResponseFamily family, std::uint32_t seed) {
  const Data data;
  Setting setting;
  setting.family = family;
  setting.numTrees = 10;
  Built<ConstantGaussianLeaf> built(data, setting, seed),
    unread(data, setting, seed);
  SamplerStateData state;
  built.sampler->getState(state);
  const RowFacts rows(data, setting, state);

  const std::vector<double> moved(n, 0.4);
  double sum = 0.0, sumOfSquares = 0.0, worst = 0.0;
  bool absent = true, weighed = true, kept = true, apart = true;
  constexpr int numRounds = 60;
  for (int round = 0; round < numRounds; ++round) {
    built.sweep(3);
    unread.sweep(3);
    const std::vector<double> fits =
      TestPeer::totalFitsInForest(built.chain(), 0);
    const double* held = TestPeer::latents(built.chain());
    const double* weights = TestPeer::workingWeights(built.chain());
    for (std::size_t i = 0; i < n; ++i) {
      absent = absent && std::isnan(held[i]);
      weighed = weighed && weights[i] > 0.0 && std::isfinite(weights[i]);
    }

    // what the chain's own next numbers would draw
    ext_rng* next = cloneRng(built.rng);
    PolyaGammaRows rule;
    InterruptPoll poll;
    const double* read = built.sampler->latents(0);
    const std::vector<double> first(read, read + n);
    double residualSquares = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const double b = rows.shape[i], psi = fits[i] + rows.anchor[i];
      const double half = 0.5 * std::fabs(psi);
      const double mean = 0.5 * b * std::tanh(half) / std::fabs(psi);
      const double variance = 0.25 * b * (std::sinh(2.0 * half) - 2.0 * half) /
        (std::pow(2.0 * half, 3.0) * std::pow(std::cosh(half), 2.0));
      const double z = (first[i] - mean) / std::sqrt(variance);
      sum += z;
      sumOfSquares += z * z;
      double other;
      rule.drawFresh(i, b, psi, next, poll, other);
      apart = apart && other != first[i];
      const double residual = rows.kappa[i] / first[i] - psi;
      residualSquares += residual * residual;
    }
    ext_rng_destroy(next);
    const double reported = built.sampler->sumOfSquaredResiduals(0);
    worst = std::max(worst, std::fabs(reported / residualSquares - 1.0));

    // a setter before the next sweep moves the anchor and no latent
    built.sampler->setOffset(round % 2 == 0 ? moved.data() : nullptr, false);
    unread.sampler->setOffset(round % 2 == 0 ? moved.data() : nullptr, false);
    kept = kept && sameBits(first, std::vector<double>(
                                     built.sampler->latents(0),
                                     built.sampler->latents(0) + n));
    double shifted = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const double residual = rows.kappa[i] / first[i] - rows.anchor[i] -
        (round % 2 == 0 ? moved[i] : 0.0) - fits[i];
      shifted += residual * residual;
    }
    worst = std::max(
      worst,
      std::fabs(built.sampler->sumOfSquaredResiduals(0) / shifted - 1.0));
    built.sampler->setOffset(nullptr, false);
    unread.sampler->setOffset(nullptr, false);
  }
  const std::string name =
    family == ResponseFamily::logistic ? "binomial" : "nbinom";
  const double count = static_cast<double>(numRounds * n);
  check(absent && weighed,
        (name + " read: the sweep's normal is a weight and no latent").c_str());
  // z's fourth moment is 3 and a little at these shapes
  check(std::fabs(sum) < 4.5 * std::sqrt(count) &&
          std::fabs(sumOfSquares - count) < 4.5 * std::sqrt(2.2 * count),
        (name + " read: the latents are Polya-Gamma at the sweep's last fit")
          .c_str());
  check(apart, (name + " read: its numbers are not the chain's next").c_str());
  check(kept, (name + " read: two reads agree, a setter between them").c_str());
  check(worst < 1e-10,
        (name + " read: the residuals are those of the latents").c_str());

  std::vector<double> given;
  const DrawHook hook{
    [](void* context, const DrawInfo* draw) {
      static_cast<std::vector<double>*>(context)->assign(draw->latents,
                                                         draw->latents + n);
      return 0;
    },
    &given, drawLatents};
  Results none;
  built.sampler->run(0, 3, none, {}, {}, hook, nullptr);
  unread.sweep(3);
  check(std::equal(given.begin(), given.end(), built.sampler->latents(0)),
        (name + " read: a draw's latents are a read's").c_str());

  SamplerStateData mine, its;
  built.sampler->getState(mine);
  unread.sampler->getState(its);
  check(statesIdentical(mine, its),
        (name + " read: a chain read from is the chain left alone").c_str());
  printf("ok: gamma block, %s reads (z %.2f, squares %.3f)\n", name.c_str(),
         sum / std::sqrt(count), sumOfSquares / count);
}

/// A state holds the direction of the sweeps and no number for a row's missing
/// latent; a sampler given it reads and draws what the one it is of does.
void testRestored() {
  const Data data;
  Setting setting;
  setting.numTrees = 10;
  setting.rows.excess = 0.3;
  std::size_t backward = 0, refused = 0;
  bool absent = true, held = true, sameReads = true, sameDraws = true;
  constexpr std::size_t numChains = 20;
  for (std::uint32_t seed = 381; seed < 381 + numChains; ++seed) {
    Built<ConstantGaussianLeaf> built(data, setting, seed),
      restored(data, setting, seed + 1000u);
    built.sweep(30);
    restored.sweep(seed % 3);
    refused += built.refused();
    const std::vector<double> read(built.sampler->latents(0),
                                   built.sampler->latents(0) + n);
    SamplerStateData state;
    built.sampler->getState(state);
    for (double latent : state.chains[0].latents)
      absent = absent && std::isnan(latent);
    const SweepDirection direction = TestPeer::sweepDirection(built.chain());
    restored.sampler->latents(0); // a read that the state is to put away
    backward += direction == SweepDirection::backward;
    check(restored.sampler->setState(state, nullptr),
          "gamma block: a state without latents goes in");
    held = held && TestPeer::sweepDirection(restored.chain()) == direction;
    // the fits are summed anew, so the two are the same to rounding
    auto near = [](double a, double b) {
      return std::fabs(a - b) <= 1e-8 * (1.0 + std::fabs(a));
    };
    const double* again = restored.sampler->latents(0);
    for (std::size_t i = 0; i < n; ++i)
      sameReads = sameReads && near(read[i], again[i]);
    for (int s = 0; s < 5; ++s) {
      built.sweep();
      restored.sweep();
      const std::vector<double>&
        mine = TestPeer::totalFitsInForest(built.chain(), 0),
        &its = TestPeer::totalFitsInForest(restored.chain(), 0);
      for (std::size_t i = 0; i < n; ++i)
        sameDraws = sameDraws && near(mine[i], its[i]);
    }
  }
  check(absent, "gamma block: a state says which rows hold no latent");
  check(backward > 2 && backward < numChains - 2 && refused > numChains,
        "gamma block: sweeps have turned before the states are taken");
  check(held, "gamma block: a state holds the direction");
  check(sameReads, "gamma block: a restored sampler reads the same latents");
  check(sameDraws, "gamma block: a restored sampler draws on as the first");
  printf("ok: gamma block, restored (%zu backward, %zu refused)\n", backward,
         refused);
}

/// A read asked to stop keeps nothing; the next one draws the same latents as
/// if it had not been asked.
void testStoppedRead() {
  const Data data;
  Setting setting;
  setting.shape = 500.0; // log-odds near 0, whose draws are sums of N units
  Built<ConstantGaussianLeaf> built(data, setting, 401u),
    twin(data, setting, 401u);
  built.sweep(5);
  twin.sweep(5);
  int calls = 0;
  bool stopped = false;
  try {
    built.sampler->latents(0, [&calls] { return ++calls == 1; });
  } catch (const Interrupted&) {
    stopped = true;
  }
  const double* read = built.sampler->latents(0);
  const double* its = twin.sampler->latents(0);
  check(stopped && std::equal(read, read + n, its),
        "gamma block: a read that is stopped keeps nothing");
  built.sweep();
  twin.sweep();
  check(rngStreamsAgree(built.rng, twin.rng, 1),
        "gamma block: a read that is stopped moves no draw");
  printf("ok: gamma block, a stopped read\n");
}

// ---- several forests -------------------------------------------------------

enum class Coupling { amplitudes, categories };

/// A sampler of several forests with the generator it draws from: two that add
/// to a binomial's log-odds, each times amplitudes that are drawn, one of them
/// and then two; or one for each category of a multinomial. Its rows take gamma
/// latents as \p rows says.
struct Several {
  static constexpr std::size_t numCategories = 3;

  ext_rng* rng;
  std::vector<double> z;
  std::vector<int> counts;
  std::unique_ptr<ConstantLeafSampler> sampler;

  Several(const Data& data, Coupling coupling, const GammaRowTestSettings& rows,
          std::uint32_t seed)
    : rng(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL)), z(n),
      counts(n * numCategories) {
    ext_rng_setSeed(rng, seed);
    SamplerOptions options;
    if (coupling == Coupling::amplitudes) {
      for (std::size_t i = 0; i < n; ++i) z[i] = static_cast<double>(i % 2);
      options.trials = data.trials.data();
      AmplitudeSpec spec;
      spec.family = ResponseFamily::logistic;
      spec.mu.numTrees = spec.tau.numTrees = 3;
      spec.z = z.data();
      sampler = std::make_unique<ConstantLeafSampler>(
        data.x.data(), data.successes.data(), n, p, nullptr, nullptr, 1.0, 3.0,
        1.0, options, spec, &rng);
    } else {
      for (std::size_t i = 0; i < n; ++i) {
        counts[i] = static_cast<int>(data.successes[i]);
        counts[n + i] = static_cast<int>(100 + i);
        counts[2 * n + i] =
          static_cast<int>(data.trials[i]) - counts[i] - counts[n + i];
      }
      MultinomialSpec spec;
      spec.numCategories = numCategories;
      spec.counts = counts.data();
      spec.trials = data.trials.data();
      spec.forest.numTrees = 3;
      sampler = std::make_unique<ConstantLeafSampler>(data.x.data(), n, p,
                                                      options, spec, &rng);
    }
    sampler->setGammaRowTestSettings(rows);
  }
  ~Several() {
    sampler.reset();
    ext_rng_destroy(rng);
  }
  Several(const Several&) = delete;
  Several& operator=(const Several&) = delete;

  Chain<ConstantGaussianLeaf>& chain() { return sampler->chain(0); }
  std::size_t numForests() const { return sampler->numForests(); }
  void sweep(std::size_t numSweeps = 1) {
    Results none;
    sampler->run(numSweeps, 0, none);
  }
  GammaBlockCounts blocks() const { return sampler->gammaBlockCounts(0); }
  SweepDirection direction(std::size_t f) {
    return TestPeer::sweepDirection(chain(), f);
  }
  /// Forest f's fits tree by tree, each less the first, which a shift of every
  /// tree by one number, the multinomial's level step, leaves alone.
  std::vector<double> fitsOf(std::size_t f) {
    std::vector<double> fits(n * chain().numTreesInForest(f));
    TestPeer::forestTreeFits(chain(), f, fits.data());
    const double first = fits[0];
    for (double& fit : fits) fit -= first;
    return fits;
  }
};

bool areNear(const std::vector<double>& a, const std::vector<double>& b) {
  for (std::size_t i = 0; i < a.size(); ++i)
    if (std::fabs(a[i] - b[i]) > 1e-10) return false;
  return true;
}

/// Each forest's trees are a block of their own, and so are each forest's
/// amplitudes: a refusal puts back that part alone and turns no direction but
/// the forest's, and an amplitude's prior variance is drawn whichever stands.
void testForestsApart(Coupling coupling) {
  const Data data;
  const GammaRowTestSettings rows{.leastTotal = 1.0, .excess = 0.2};
  const bool hasAmplitudes = coupling == Coupling::amplitudes;
  // how often a forest was refused between two that were not the same
  std::size_t alone[3] = {0, 0, 0}, amplitudesRefused[2] = {0, 0};
  bool turned = true, counted = true, redrawn = true, held = true;
  for (std::uint32_t seed = 411; seed < 431; ++seed) {
    Several built(data, coupling, rows, seed);
    const std::size_t numForests = built.numForests();
    built.sweep(20 + seed % 3);
    for (int s = 0; s < 10; ++s) {
      std::vector<std::vector<double>> fits, amplitudes;
      std::vector<SweepDirection> directions;
      for (std::size_t f = 0; f < numForests; ++f) {
        fits.push_back(built.fitsOf(f));
        directions.push_back(built.direction(f));
        if (hasAmplitudes)
          amplitudes.push_back(TestPeer::amplitudeBlock(built.chain(), f));
      }
      const double variance =
        hasAmplitudes ? TestPeer::amplitudePrior(built.chain(), 0).variance : 0;
      const GammaBlockCounts before = built.blocks();
      built.sweep();
      const GammaBlockCounts after = built.blocks();

      std::size_t refused = 0, last = numForests;
      for (std::size_t f = 0; f < numForests; ++f) {
        const bool stands = areNear(fits[f], built.fitsOf(f));
        turned = turned && directions[f] != SweepDirection::undrawn &&
                 (built.direction(f) != directions[f]) == stands;
        if (stands) {
          ++refused;
          last = f;
        }
      }
      if (refused == 1) ++alone[last];
      for (std::size_t f = 0; f < amplitudes.size(); ++f) {
        if (!sameBits(amplitudes[f],
                      TestPeer::amplitudeBlock(built.chain(), f)))
          continue;
        ++refused;
        ++amplitudesRefused[f];
      }
      counted = counted && after.refused - before.refused == refused &&
                after.blocks - before.blocks == numForests + amplitudes.size();
      redrawn = redrawn &&
        (!hasAmplitudes ||
         TestPeer::amplitudePrior(built.chain(), 0).variance != variance);
    }
    SamplerStateData state;
    built.sampler->getState(state);
    Several restored(data, coupling, rows, seed + 100u);
    check(restored.sampler->setState(state, nullptr),
          "gamma block: a state of several forests goes in");
    for (std::size_t f = 0; f < numForests; ++f)
      held = held && restored.direction(f) == built.direction(f);
  }
  bool eachAlone = true;
  for (std::size_t f = 0; f < (hasAmplitudes ? 2u : 3u); ++f)
    eachAlone = eachAlone && alone[f] > 5;
  const std::string name =
    hasAmplitudes ? "two forests: " : "a forest a category: ";
  check(eachAlone && turned,
        (name + "a refusal turns the direction of its own forest").c_str());
  check(counted, (name + "each part's draws are one block").c_str());
  check(held, (name + "a state holds each forest's direction").c_str());
  if (hasAmplitudes)
    check(amplitudesRefused[0] > 5 && amplitudesRefused[1] > 5 && redrawn,
          "two forests: a refusal leaves a forest's amplitudes and not their "
          "prior variance");
  printf("ok: gamma block, %sblocks apart (%zu, %zu, %zu refused alone)\n",
         name.c_str(), alone[0], alone[1], alone[2]);
}

/// A row that a forest gives weight 0 is not in the ratio of its trees and is
/// in every other; a row that one gives a weight between has a Polya-Gamma
/// latent, a new one every sweep.
void testForestWeights() {
  const Data data;
  const GammaRowTestSettings rows{.leastTotal = 1.0, .excess = 0.4};
  Several built(data, Coupling::amplitudes, rows, 441u);
  const std::vector<double> none(n, 0.0);
  check(built.sampler->setForestWeights(1, none.data()),
        "gamma block: a forest's weights go in");
  built.sweep(5);
  // the second forest reads no row: its trees are draws from their prior
  std::size_t refused[3] = {0, 0, 0};
  for (int s = 0; s < 200; ++s) {
    const SweepDirection first = built.direction(0),
                         second = built.direction(1);
    const std::vector<double> amplitudes =
      TestPeer::amplitudeBlock(built.chain(), 1);
    built.sweep();
    refused[0] += built.direction(0) != first;
    refused[1] += built.direction(1) != second;
    refused[2] +=
      sameBits(amplitudes, TestPeer::amplitudeBlock(built.chain(), 1));
  }
  check(refused[0] > 20 && refused[1] == 0 && refused[2] > 20,
        "gamma block: rows that a forest weighs by 0 are out of its trees' "
        "ratio and in the others'");

  std::vector<double> some(n, 1.0);
  some[7] = 0.5;
  some[9] = 0.0;
  built.sampler->setLatentMethod(LatentMethod::step);
  built.sampler->setForestWeights(1, some.data());
  bool apart = true;
  auto hasLatent = [&](std::size_t i) {
    return !std::isnan(TestPeer::latents(built.chain())[i]);
  };
  for (int s = 0; s < 5; ++s) {
    built.sweep();
    for (std::size_t i = 0; i < n; ++i)
      apart = apart && hasLatent(i) == (i == 7);
  }
  apart = apart && built.sampler->latentStepCounts(0).steps == 0;
  built.sampler->setForestWeights(1, nullptr);
  built.sweep();
  check(apart && !hasLatent(7),
        "gamma block: a row that a forest weighs by 0.5 has a new Polya-Gamma "
        "latent every sweep");
  printf("ok: gamma block, forest weights (%zu, %zu, %zu refused)\n",
         refused[0], refused[1], refused[2]);
}

/// A fit with no large total throws no coin, copies nothing and decides
/// nothing, and chains with one start in either direction.
void testNoBlock() {
  const Data data;
  Setting setting;
  setting.rows = {.leastTotal = 1e6, .excess = 0.0};
  Built<ConstantGaussianLeaf> small(data, setting, 321u);
  small.sweep(10);
  check(TestPeer::sweepDirection(small.chain()) == SweepDirection::undrawn &&
          TestPeer::blockCopiesNothing(small.chain()) &&
          small.sampler->gammaBlockCounts(0).blocks == 0,
        "gamma block: a fit with no large total has no block");
  setting.rows = {.leastTotal = 1.0, .excess = 0.0};
  std::size_t backward = 0;
  for (std::uint32_t seed = 331; seed < 371; ++seed) {
    Built<ConstantGaussianLeaf> built(data, setting, seed);
    built.sweep();
    const bool turned = built.refused() != 0;
    backward += (TestPeer::sweepDirection(built.chain()) ==
                 SweepDirection::backward) != turned;
  }
  for (Coupling coupling : {Coupling::amplitudes, Coupling::categories}) {
    Several several(data, coupling, {.leastTotal = 1e6, .excess = 0.0}, 372u);
    several.sweep(10);
    bool undrawn = several.blocks().blocks == 0 &&
                   TestPeer::blockCopiesNothing(several.chain());
    for (std::size_t f = 0; f < several.numForests(); ++f)
      undrawn = undrawn && several.direction(f) == SweepDirection::undrawn;
    check(undrawn, "gamma block: several forests with no large total have no "
                   "block");
  }
  // 40 fair coins fall outside this less than once in 10^5
  check(backward > 6 && backward < 34,
        "gamma block: a chain starts in either direction");
  printf("ok: gamma block, none without a large total\n");
}

} // namespace

void runGammablockTests() {
  testDecision();
  testSums<ConstantGaussianLeaf>();
  testSums<LinearGaussianLeaf>();
  testSums<MonotoneConstantGaussianLeaf>();
  testMirror<ConstantGaussianLeaf>();
  testMirror<LinearGaussianLeaf>();
  testRefusal<ConstantGaussianLeaf>(ResponseFamily::nbinom, 0.75);
  testRefusal<ConstantGaussianLeaf>(ResponseFamily::logistic, 0.25);
  testRefusal<LinearGaussianLeaf>(ResponseFamily::nbinom, 0.1);
  testRefusal<MonotoneConstantGaussianLeaf>(ResponseFamily::logistic, 0.1);
  testCutShort();
  testRowsOut();
  testRowsBelow();
  testRead(ResponseFamily::nbinom, 371u);
  testRead(ResponseFamily::logistic, 372u);
  testRestored();
  testStoppedRead();
  testNoBlock();
  testForestsApart(Coupling::amplitudes);
  testForestsApart(Coupling::categories);
  testForestWeights();
}
