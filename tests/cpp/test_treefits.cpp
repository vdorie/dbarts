// A tree's fits by row, over every leaf model: what the engine adds to a
// forest's total, takes from it and sums it from off the sweep.

#include "common.hpp"

namespace {

/// A step function and a slope over two uniform predictors, with noise.
struct Rows {
  std::size_t n;
  std::vector<double> x, y;

  Rows(std::size_t numRows, ext_rng* rng)
    : n(numRows), x(2 * numRows), y(numRows) {
    for (double& v : x) v = ext_rng_simulateContinuousUniform(rng);
    for (std::size_t i = 0; i < n; ++i)
      y[i] = (x[i] < 0.4 ? -1.0 : 1.0) + 2.0 * x[n + i] +
        0.2 * ext_rng_simulateStandardNormal(rng);
  }
};

/// Whether two vectors hold the same bits.
bool sameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() &&
    (a.empty() ||
     std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

/// The sites off the sweep that read a tree's fits, each against a loop over
/// the values its leaf model holds, to the bit.
template <IntegrableLeafModel L, typename R = double>
void testOffTheSweep(SamplerOptions options, const char* leaf) {
  auto label = [&](const char* what) {
    static std::string text;
    text = std::string("tree fits, ") + leaf + " leaf: " + what;
    return text.c_str();
  };
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261223);
  const std::size_t n = 203;
  const Rows rows(n, rng);
  options.numTrees = 7;  // four a pass, then three alone
  options.numChains = 1;
  options.numThreads = 1;
  Sampler<L, R> sampler(rows.x.data(), rows.y.data(), n, 2, nullptr, nullptr,
                        ResponseFamily::gaussian, 1.0, 3.0, 0.1, options, &rng);
  auto& chain = sampler.chain(0);
  Results none;

  auto treeFits = [&]() {
    std::vector<double> fits(n * options.numTrees);
    for (std::size_t t = 0; t < options.numTrees; ++t)
      for (std::size_t i = 0; i < n; ++i)
        fits[t * n + i] = TestPeer::heldTreeFit(chain, 0, t, i);
    return fits;
  };
  // from zero and in tree order, as the prior draw adds and a settled chain
  // sums
  auto summed = [&](const std::vector<double>& fits) {
    std::vector<double> total(n, 0.0);
    for (std::size_t t = 0; t < options.numTrees; ++t)
      for (std::size_t i = 0; i < n; ++i) total[i] += fits[t * n + i];
    return total;
  };

  bool reads = true, adds = true, subtracts = true, sums = true;
  bool adjusted = false;
  for (std::size_t sweep = 0; sweep < 6; ++sweep) {
    sampler.run(0, 1, none);
    const std::vector<double> fits = treeFits();
    std::vector<double> read(fits.size());
    TestPeer::forestTreeFits(chain, 0, read.data());
    reads = reads && sameBits(read, fits);
    for (std::size_t t = 0; t < options.numTrees; ++t) {
      std::vector<double> expected = TestPeer::totalFitsInForest(chain, 0);
      for (std::size_t i = 0; i < n; ++i) expected[i] -= fits[t * n + i];
      TestPeer::subtractTreeFits(chain, 0, t);
      subtracts =
        subtracts && sameBits(TestPeer::totalFitsInForest(chain, 0), expected);
      for (std::size_t i = 0; i < n; ++i) expected[i] += fits[t * n + i];
      TestPeer::addTreeFits(chain, 0, t);
      adds = adds && sameBits(TestPeer::totalFitsInForest(chain, 0), expected);
      for (std::size_t i = 1; i < n; ++i)
        adjusted = adjusted || fits[t * n + i] != fits[t * n];
    }
    TestPeer::rebuildTotalFits(chain);
    sums = sums &&
      sameBits(TestPeer::totalFitsInForest(chain, 0), summed(fits));
  }
  check(adjusted, label("some tree's fits differ by row"));
  check(reads, label("the read of every tree's fits"));
  check(subtracts, label("a tree's fits taken from the total"));
  check(adds, label("a tree's fits added to the total"));
  check(sums, label("the total summed from the trees"));

  sampler.sampleNodeParametersFromPrior();
  check(sameBits(TestPeer::totalFitsInForest(chain, 0), summed(treeFits())),
        label("the total of a draw from the prior"));
  ext_rng_destroy(rng);
}

}  // namespace

void runTreeFitsTests() {
  const std::size_t covariates[] = {1};
  const std::int8_t directions[] = {1, 0};
  SamplerOptions plain;
  SamplerOptions monotone;
  monotone.monotoneDirections = directions;
  SamplerOptions linear;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  SamplerOptions gp = linear;
  gp.gpMaxLeafSize = 210;

  testOffTheSweep<ConstantGaussianLeaf>(plain, "constant");
  testOffTheSweep<ConstantGaussianLeaf, float>(plain, "constant, fp32");
  testOffTheSweep<MonotoneConstantGaussianLeaf>(monotone, "monotone");
  testOffTheSweep<LinearGaussianLeaf>(linear, "linear");
  testOffTheSweep<GPGaussianLeaf>(gp, "gp");
  printf("ok: a tree's fits off the sweep, over every leaf model\n");
}
