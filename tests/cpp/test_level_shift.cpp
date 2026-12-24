// The chain view's shared level move (ChainView::drawSharedLevelShift) against
// closed forms, the code that runs the BART sampler inside a larger sampler
// played by the test: (a) the orbit alone, frozen trees and fixed k, the move
// called N times with the test's own step after each, against the Gaussian the
// joint gives the orbit, computed from the joint precision rather than from
// the per-tree factorization the move uses, on gaussian, probit and logistic
// responses, the last with its Polya-Gamma latents held and its working
// response rebuilt from them; precision 0 against the forest's own factor;
// every status through the flat C API's view; and the draws of a hooked run
// at one and two threads.
//
// Each case owns its generators and draws nothing from the shared runif01
// stream.

#include "common.hpp"

#include <numbers>
#include <numeric>

#include "bridge_core.hpp"

using bartcore_bridge::ShippedSweepHook;

namespace {

constexpr std::size_t levelN = 120, levelTrees = 6, orbitCalls = 40000;
// iid draws: a mean's standard error is sd / sqrt(N) and a variance ratio's
// sd is sqrt(2 / (N - 1)); five of either is a false failure of about 6e-7
// per quantity at any seed
constexpr double orbitBound = 5.0;

/// The larger of a running worst and \p value, and NaN from the first NaN
/// on, so a bound on the result fails: a refused call leaves its shift NaN,
/// which std::max(worst, value) would drop.
double worse(double worst, double value) {
  return std::isnan(value) ? value : std::max(worst, value);
}

// ---- small dense algebra, row-major ----------------------------------------

/// X solving A X = B, A (n x n) symmetric positive definite, B (n x m).
std::vector<double> solvePositiveDefinite(const std::vector<double>& A,
                                          std::size_t n, std::vector<double> B,
                                          std::size_t m) {
  std::vector<double> L(n * n, 0.0);
  for (std::size_t j = 0; j < n; ++j) {
    double d = A[j * n + j];
    for (std::size_t k = 0; k < j; ++k) d -= L[j * n + k] * L[j * n + k];
    L[j * n + j] = std::sqrt(d);
    for (std::size_t i = j + 1; i < n; ++i) {
      double s = A[i * n + j];
      for (std::size_t k = 0; k < j; ++k) s -= L[i * n + k] * L[j * n + k];
      L[i * n + j] = s / L[j * n + j];
    }
  }
  for (std::size_t c = 0; c < m; ++c) {
    for (std::size_t i = 0; i < n; ++i) {
      double s = B[i * m + c];
      for (std::size_t k = 0; k < i; ++k) s -= L[i * n + k] * B[k * m + c];
      B[i * m + c] = s / L[i * n + i];
    }
    for (std::size_t i = n; i-- > 0;) {
      double s = B[i * m + c];
      for (std::size_t k = i + 1; k < n; ++k) s -= L[k * n + i] * B[k * m + c];
      B[i * m + c] = s / L[i * n + i];
    }
  }
  return B;
}

// ---- the larger sampler's side ---------------------------------------------

/// One block of group effects in the non-centered chart: K levels of p
/// standardized effects z_j, b_j = T z_j with T lower triangular, each row's
/// design r_i in its level's columns, and the level direction v with
/// r_i'v = 1 on every row. w = T^-1 v is the direction z moves along.
struct HostBlock {
  std::size_t p = 0, K = 0;
  std::vector<double> T, v, w, z, design;
  std::vector<std::size_t> level;
  double taken = 0.0;  // the cumulative d this block has been lowered by

  HostBlock(std::size_t p_, std::size_t K_, std::vector<double> T_,
            std::vector<double> v_)
    : p(p_), K(K_), T(std::move(T_)), v(std::move(v_)), w(p_), z(K_ * p_),
      design(levelN * p_), level(levelN) {
    for (std::size_t r = 0; r < p; ++r) {
      double s = v[r];
      for (std::size_t c = 0; c < r; ++c) s -= T[r * p + c] * w[c];
      w[r] = s / T[r * p + r];
    }
  }
  double omega() const {
    double norm = 0.0;
    for (double x : w) norm += x * x;
    return static_cast<double>(K) * norm;
  }
  double location() const {
    double sum = 0.0;
    for (std::size_t j = 0; j < K; ++j)
      for (std::size_t r = 0; r < p; ++r) sum += w[r] * z[j * p + r];
    return sum / omega();
  }
  /// Row i's part of the linear predictor, r_i' T z_level(i).
  double eta(std::size_t i) const {
    const double* zj = z.data() + level[i] * p;
    double sum = 0.0;
    for (std::size_t r = 0; r < p; ++r) {
      double b = 0.0;
      for (std::size_t c = 0; c <= r; ++c) b += T[r * p + c] * zj[c];
      sum += design[i * p + r] * b;
    }
    return sum;
  }
};

/// The blocks the move trades the forest's level against: an intercept with
/// a correlated slope over five levels, and a scalar intercept over four.
/// factor() is the Gaussian factor on the total S they fall by, and lower()
/// the step that splits S across them (the proof's step 3).
struct Host {
  std::vector<HostBlock> blocks;
  ext_rng* rng;

  Host(const std::vector<double>& slope, ext_rng* generator) : rng(generator) {
    blocks.emplace_back(2, 5, std::vector<double>{0.8, 0.0, 0.3, 0.5},
                        std::vector<double>{1.0, 0.0});
    blocks.emplace_back(1, 4, std::vector<double>{0.6},
                        std::vector<double>{1.0});
    for (std::size_t i = 0; i < levelN; ++i) {
      blocks[0].level[i] = i % 5;
      blocks[0].design[2 * i] = 1.0;
      blocks[0].design[2 * i + 1] = slope[i];
      blocks[1].level[i] = (i / 3) % 4;
      blocks[1].design[i] = 1.0;
    }
    for (HostBlock& block : blocks)
      for (double& z : block.z) z = ext_rng_simulateStandardNormal(rng);
  }
  void factor(double& precision, double& location) const {
    double sumVariance = 0.0, sumLocation = 0.0;
    for (const HostBlock& block : blocks) {
      sumVariance += 1.0 / block.omega();
      sumLocation += block.location();
    }
    precision = 1.0 / sumVariance;
    location = sumLocation;
  }
  void lower(double S) {
    std::size_t G = blocks.size();
    std::vector<double> u(G), Y(G);
    double sumU = 0.0, sumY = 0.0;
    for (std::size_t g = 0; g < G; ++g) {
      u[g] = 1.0 / blocks[g].omega();
      Y[g] = blocks[g].location() +
             std::sqrt(u[g]) * ext_rng_simulateStandardNormal(rng);
      sumU += u[g];
      sumY += Y[g];
    }
    for (std::size_t g = 0; g < G; ++g) {
      HostBlock& block = blocks[g];
      double d = Y[g] - u[g] * (sumY - S) / sumU;
      block.taken += d;
      for (std::size_t j = 0; j < block.K; ++j)
        for (std::size_t r = 0; r < block.p; ++r)
          block.z[j * block.p + r] -= d * block.w[r];
    }
  }
  double eta(std::size_t i) const {
    double sum = 0.0;
    for (const HostBlock& block : blocks) sum += block.eta(i);
    return sum;
  }
};

// ---- (a) the orbit alone ---------------------------------------------------

/// One fixture of (a). weighted gives the rows weights, whole counts on a
/// logistic response, and zeroes one leaf's; binomial (logistic only) gives
/// the rows trials, one row none.
struct OrbitCase {
  const char* label;
  ResponseFamily family = ResponseFamily::gaussian;
  bool weighted = false, masked = false, blocked = false, emptyLeaf = false,
       stale = false, binomial = false;
  std::uint32_t seed = 1;
};

/// One occupied leaf of the forest, its reference prior sd from the model's
/// definition, and whether the move should carry it.
struct LeafCoordinate {
  std::size_t tree;
  std::int32_t node;
  double sd;
  bool moves;
};

/// Running first and second moments of one scalar.
struct Moments {
  double sum = 0.0, sumSquares = 0.0;
  void add(double x) {
    sum += x;
    sumSquares += x * x;
  }
  /// |mean - target| in standard errors, and |s^2 / variance - 1| in its sds.
  void score(double mean, double variance, std::size_t N, double& meanZ,
             double& varianceZ) const {
    double n = static_cast<double>(N);
    double m = sum / n, s2 = (sumSquares - n * m * m) / (n - 1.0);
    meanZ = std::fabs(m - mean) / std::sqrt(variance / n);
    varianceZ = std::fabs(s2 / variance - 1.0) / std::sqrt(2.0 / (n - 1.0));
  }
};

template <IntegrableLeafModel L, typename ResidT = double>
void runOrbitCase(const OrbitCase& spec) {
  constexpr bool monotone = std::is_same_v<L, MonotoneConstantGaussianLeaf>;
  const bool logistic = spec.family == ResponseFamily::logistic;
  const std::size_t n = levelN, p = monotone ? 1 : 2, zeroTrialRow = 5;
  std::vector<double> x(n * p), y(n), offset(n), weights(n), active(n, 1.0),
    slope(n), trials(spec.binomial ? n : 0);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
    if (p > 1) x[n + i] = static_cast<double>((i * 11) % n) / n;
    slope[i] = x[i] - 0.5;
    double f = 2.0 * x[i] + std::sin(6.0 * x[(p - 1) * n + i]);
    double noise = 0.3 * std::cos(static_cast<double>(7 * i));
    bool success = f + noise > 1.0;
    if (spec.binomial) {
      trials[i] = i == zeroTrialRow ? 0.0 : static_cast<double>(1 + i % 4);
      y[i] = std::floor(trials[i] * (success ? 0.75 : 0.25));
    } else {
      y[i] = spec.family == ResponseFamily::gaussian ? 4.0 * (f + noise) + 10.0
             : success                               ? 1.0
                                                     : 0.0;
    }
    offset[i] = 0.2 * std::cos(static_cast<double>(i));
    // a logistic response reads its weights as whole counts
    weights[i] = logistic ? static_cast<double>(1 + i % 3)
                          : 1.0 + 0.5 * std::sin(static_cast<double>(i));
  }
  const std::int8_t directions[] = {1};
  const std::int32_t blockOfColumn[] = {0, 1};
  const std::size_t blockTreeCounts[] = {2, 4};
  SamplerOptions options;
  options.numTrees = levelTrees;
  options.levelGibbs = LevelGibbsMode::off;
  if (spec.binomial) options.trials = trials.data();
  if (monotone) options.monotoneDirections = directions;
  if (spec.blocked) {
    options.numBlocks = 2;
    options.blockOfColumn = blockOfColumn;
    options.blockTreeCounts = blockTreeCounts;
  }
  ext_rng* chainRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng* hostRng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(chainRng, spec.seed);
  ext_rng_setSeed(hostRng, spec.seed + 1u);
  Sampler<L, ResidT> sampler(x.data(), y.data(), n, p,
                             spec.weighted ? weights.data() : nullptr,
                             offset.data(), spec.family, 1.0, 3.0,
                             0.37804942330213542, options, &chainRng);
  // four cuts from one row of column 0 to the next, so that a leaf can be split
  // with every row on one side
  std::vector<double> cuts(4 * n - 1);
  for (std::size_t c = 0; c < cuts.size(); ++c)
    cuts[c] = (static_cast<double>(c) + 0.5) / static_cast<double>(4 * n);
  const double* const cutsOfColumn[] = {cuts.data()};
  const std::uint32_t numCuts[] = {static_cast<std::uint32_t>(cuts.size())};
  const std::size_t cutColumn[] = {0};
  sampler.setCutPoints(cutsOfColumn, numCuts, cutColumn, 1, x.data());
  Results none;
  sampler.run(80, 0, none);
  auto& chain = sampler.chain(0);
  char what[200];

  // the fixture's trees: the stranded empty leaf's, then one each for the
  // masked rows, the zero-weight rows and the stale map, all distinct
  std::size_t emptyTree = levelTrees;
  if (spec.emptyLeaf) {
    auto [t, node] = TestPeer::strandEmptyLeaf(chain, 0.0);
    emptyTree = t;
    // the constrained leaf keeps its cone: the empty left child takes its
    // occupied sibling's value, which every order relation admits
    if (monotone && t < levelTrees)
      TestPeer::muByTree(chain, t)[static_cast<std::size_t>(node)] =
        TestPeer::muByTree(chain, t)[static_cast<std::size_t>(node) + 1];
    std::snprintf(what, sizeof what, "%s: an empty leaf is stranded",
                  spec.label);
    check(t < levelTrees, what);
  }
  auto smallestLeaf = [&](std::size_t t) {
    const Tree& tree = chain.treeInForest(0, t);
    std::vector<std::int32_t> bottoms;
    tree.fillBottom(0, bottoms);
    std::int32_t best = -1;
    for (std::int32_t b : bottoms)
      if (!tree.leafIsEmpty(b) &&
          (best < 0 || tree.at(b).numObservations() <
                         tree.at(best).numObservations()))
        best = b;
    return bottoms.size() > 1 ? best : -1;
  };
  std::vector<std::size_t> spare;
  for (std::size_t t = 0; t < levelTrees; ++t)
    if (t != emptyTree && smallestLeaf(t) >= 0) spare.push_back(t);
  std::snprintf(what, sizeof what, "%s: three split trees beside the empty "
                "leaf's", spec.label);
  check(spare.size() >= 3, what);
  if (spare.size() < 3) return;
  std::size_t staleTree = levelTrees;
  if (spec.masked) {
    std::size_t t = spare[0];
    std::int32_t leaf = smallestLeaf(t);
    for (std::size_t i = 0; i < n; ++i)
      active[i] = TestPeer::leafOf(chain, t)[i] ==
                    static_cast<std::uint32_t>(leaf) ? 0.0 : 1.0;
    sampler.setActiveRows(active.data());
  }
  if (spec.weighted) {
    std::size_t t = spare[1];
    std::int32_t leaf = smallestLeaf(t);
    for (std::size_t i = 0; i < n; ++i)
      if (TestPeer::leafOf(chain, t)[i] == static_cast<std::uint32_t>(leaf))
        weights[i] = 0.0;
    sampler.setWeights(weights.data());
  }
  if (spec.stale) {
    staleTree = spare[2];
    TestPeer::markLeafOfStale(chain, staleTree);
  }

  // the larger sampler: its effects in the chain's offset, which the chain
  // then borrows from this buffer, as it borrows the flat C API's
  Host host(slope, hostRng);
  std::vector<double> offsetBuffer(n);
  for (std::size_t i = 0; i < n; ++i) offsetBuffer[i] = offset[i] + host.eta(i);
  chain.setOffsetHoldingScale(offsetBuffer.data());

  // ---- the reference, from the joint precision over (mu, z) --------------
  const double rho = chain.fitScale();
  const double k = TestPeer::forestK(chain);
  const double cInflation = std::sqrt(std::numbers::pi / (std::numbers::pi - 1.0));
  std::vector<LeafCoordinate> leaves;
  std::vector<std::size_t> movingTrees;
  for (std::size_t t = 0; t < levelTrees; ++t) {
    const Tree& tree = chain.treeInForest(0, t);
    std::vector<std::int32_t> bottoms;
    tree.fillBottom(0, bottoms);
    std::vector<std::size_t> count(tree.nodes.size(), 0);
    for (std::size_t i = 0; i < n; ++i) ++count[TestPeer::leafOf(chain, t)[i]];
    bool anyEmpty = false;
    for (std::int32_t b : bottoms) anyEmpty |= count[b] == 0;
    // blocks(): a group of m_g of the m trees takes sqrt(m / (G m_g)) on the
    // leaf scale; one monotone column relates every pair of adjacent leaves,
    // so a leaf is constrained exactly when its tree has split
    double scale = TestPeer::leafScale(chain, 0);
    if (spec.blocked)
      scale *= std::sqrt(static_cast<double>(levelTrees) /
                         (2.0 * static_cast<double>(blockTreeCounts[t < 2 ? 0 : 1])));
    double sd = scale / k * (monotone && bottoms.size() > 1 ? cInflation : 1.0);
    bool moves = t != staleTree && !(monotone && anyEmpty);
    if (moves) movingTrees.push_back(t);
    for (std::int32_t b : bottoms)
      if (count[b] > 0) leaves.push_back({t, b, sd, moves});
  }
  std::size_t numLeaves = leaves.size(), numZ = 0;
  std::vector<std::size_t> zStart;
  for (const HostBlock& block : host.blocks) {
    zStart.push_back(numLeaves + numZ);
    numZ += block.K * block.p;
  }
  const std::size_t Q = numLeaves + numZ, G = host.blocks.size();
  const std::size_t H = movingTrees.size() + G - 1;
  // the design D (n x Q) on the original scale: rho on a row's leaf, and
  // r_i' T in its level's columns of each block
  std::vector<double> D(n * Q, 0.0);
  for (std::size_t q = 0; q < numLeaves; ++q)
    for (std::size_t i = 0; i < n; ++i)
      if (TestPeer::leafOf(chain, leaves[q].tree)[i] ==
          static_cast<std::uint32_t>(leaves[q].node))
        D[i * Q + q] = rho;
  for (std::size_t g = 0; g < G; ++g) {
    const HostBlock& block = host.blocks[g];
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t c = 0; c < block.p; ++c) {
        double entry = 0.0;
        for (std::size_t r = c; r < block.p; ++r)
          entry += block.design[i * block.p + r] * block.T[r * block.p + c];
        D[i * Q + zStart[g] + block.level[i] * block.p + c] = entry;
      }
  }
  // the joint precision: the likelihood's D'WD, W the precisions the trees
  // read (rows out of it weigh 0; a logistic response's are its held
  // latents, so the joint is the one given them), and the prior's diagonal,
  // 1 / sd^2 on a leaf and 1 on a standardized effect
  const double* precisions = TestPeer::workingWeights(chain);
  std::vector<double> Lambda(Q * Q, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    double weight = precisions != nullptr ? precisions[i] : 1.0;
    if (weight == 0.0) continue;
    for (std::size_t a = 0; a < Q; ++a) {
      if (D[i * Q + a] == 0.0) continue;
      for (std::size_t b = 0; b < Q; ++b)
        Lambda[a * Q + b] += weight * D[i * Q + a] * D[i * Q + b];
    }
  }
  for (std::size_t q = 0; q < numLeaves; ++q)
    Lambda[q * Q + q] += 1.0 / (leaves[q].sd * leaves[q].sd);
  for (std::size_t q = numLeaves; q < Q; ++q) Lambda[q * Q + q] += 1.0;
  // the orbit's basis E (Q x H): a moving tree's leaves up by 1 against block
  // 0 down by rho along w_0, then each further block down by 1 along its w
  // against block 0 up by 1
  std::vector<double> E(Q * H, 0.0);
  auto lowerBlock = [&](std::size_t col, std::size_t g, double amount) {
    const HostBlock& block = host.blocks[g];
    for (std::size_t j = 0; j < block.K; ++j)
      for (std::size_t r = 0; r < block.p; ++r)
        E[(zStart[g] + j * block.p + r) * H + col] -= amount * block.w[r];
  };
  for (std::size_t e = 0; e < movingTrees.size(); ++e) {
    for (std::size_t q = 0; q < numLeaves; ++q)
      if (leaves[q].tree == movingTrees[e]) E[q * H + e] = 1.0;
    lowerBlock(e, 0, rho);
  }
  for (std::size_t g = 1; g < G; ++g) {
    lowerBlock(movingTrees.size() + g - 1, g, 1.0);
    lowerBlock(movingTrees.size() + g - 1, 0, -1.0);
  }
  // the likelihood is flat along the orbit, so the joint's linear term
  // D'W(y - o)/sigma^2 drops from E'(b - Lambda x0) and the orbit is
  // N(-(E'LE)^-1 E'L x0, (E'LE)^-1)
  double worstDE = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t h = 0; h < H; ++h) {
      double s = 0.0;
      for (std::size_t q = 0; q < Q; ++q) s += D[i * Q + q] * E[q * H + h];
      worstDE = worse(worstDE, std::fabs(s));
    }
  std::snprintf(what, sizeof what, "%s: the design annihilates the orbit "
                "(worst %.3g)", spec.label, worstDE);
  check(worstDE < 1e-12, what);
  std::vector<double> x0(Q);
  for (std::size_t q = 0; q < numLeaves; ++q)
    x0[q] = TestPeer::muByTree(chain, leaves[q].tree)[leaves[q].node];
  for (std::size_t g = 0; g < G; ++g)
    std::copy(host.blocks[g].z.begin(), host.blocks[g].z.end(),
              x0.begin() + static_cast<std::ptrdiff_t>(zStart[g]));
  std::vector<double> LE(Q * H, 0.0), A(H * H, 0.0), rhs(H, 0.0);
  for (std::size_t a = 0; a < Q; ++a)
    for (std::size_t b = 0; b < Q; ++b) {
      if (Lambda[a * Q + b] == 0.0) continue;
      for (std::size_t h = 0; h < H; ++h)
        LE[a * H + h] += Lambda[a * Q + b] * E[b * H + h];
    }
  for (std::size_t h = 0; h < H; ++h) {
    for (std::size_t g = 0; g < H; ++g)
      for (std::size_t q = 0; q < Q; ++q)
        A[h * H + g] += E[q * H + h] * LE[q * H + g];
    for (std::size_t q = 0; q < Q; ++q) rhs[h] -= LE[q * H + h] * x0[q];
  }
  std::vector<double> mean = solvePositiveDefinite(A, H, rhs, 1);
  std::vector<double> identity(H * H, 0.0);
  for (std::size_t h = 0; h < H; ++h) identity[h * H + h] = 1.0;
  std::vector<double> covariance = solvePositiveDefinite(A, H, identity, H);
  // the scored quantities as functionals of the orbit coordinates: each
  // moving tree's c_t, 1'c, and each block's d (block 0's is rho 1'c less
  // the others')
  std::size_t numMoving = movingTrees.size();
  std::vector<std::vector<double>> functionals;
  for (std::size_t e = 0; e < numMoving; ++e) {
    functionals.emplace_back(H, 0.0);
    functionals.back()[e] = 1.0;
  }
  functionals.emplace_back(H, 0.0);
  for (std::size_t e = 0; e < numMoving; ++e) functionals.back()[e] = 1.0;
  functionals.emplace_back(H, 0.0);
  for (std::size_t e = 0; e < numMoving; ++e) functionals.back()[e] = rho;
  for (std::size_t g = 1; g < G; ++g) {
    functionals.back()[numMoving + g - 1] = -1.0;
    functionals.emplace_back(H, 0.0);
    functionals.back()[numMoving + g - 1] = 1.0;
  }

  // ---- the calls ----------------------------------------------------------
  std::vector<std::vector<double>> mu0(levelTrees);
  for (std::size_t t = 0; t < levelTrees; ++t)
    mu0[t] = TestPeer::muByTree(chain, t);
  std::vector<double> totals(TestPeer::totalFitsInForest(chain, 0));
  std::vector<double> gap0(n);
  for (std::size_t i = 0; i < n; ++i)
    gap0[i] = TestPeer::workingResponse(chain)[i] - totals[i];
  std::vector<std::size_t> representative(numMoving);
  for (std::size_t e = 0; e < numMoving; ++e)
    for (std::size_t q = numLeaves; q-- > 0;)
      if (leaves[q].tree == movingTrees[e]) representative[e] = q;
  std::vector<Moments> moments(functionals.size());
  std::vector<double> previous(numMoving, 0.0), c(numMoving);
  bool everyCallDone = true, heldStill = true;
  double worstUniform = 0.0, worstShift = 0.0, worstTotal = 0.0,
         worstGap = 0.0, worstOffset = 0.0;
  // a logistic response: its latents as the burn-in drew them; each row's
  // kappa = q (y - n / 2), formed here from the counts q in force (a count
  // of 0 stated at 1), the trials n (1 on a binary response) and y; and
  // the log-odds and log-likelihood the move must hold
  const ResponseModel& response = TestPeer::response(chain);
  std::vector<double> latents, kappa, psi;
  double logLikelihood = 0.0;
  bool latentsHeld = true;
  double worstWorkingUlps = 0.0, worstPsi = 0.0, worstLogLikelihood = 0.0;
  if (logistic) {
    latents.assign(TestPeer::latents(chain), TestPeer::latents(chain) + n);
    for (std::size_t i = 0; i < n; ++i) {
      double count = spec.weighted && weights[i] != 0.0 ? weights[i] : 1.0;
      kappa.push_back(count * (y[i] - 0.5 * (spec.binomial ? trials[i] : 1.0)));
      psi.push_back(totals[i] + offsetBuffer[i]);
    }
    logLikelihood = response.logLikelihoodAtScaledFits(totals.data(), nullptr,
                                                       1.0);
  }
  for (std::size_t call = 0; call < orbitCalls; ++call) {
    double precision, location, S = std::numeric_limits<double>::quiet_NaN();
    host.factor(precision, location);
    everyCallDone &= chain.drawSharedLevelShift(precision, location,
                                                offsetBuffer.data(), &S) ==
                     LevelShiftOutcome::done;
    host.lower(S);
    double appliedSum = 0.0;
    for (std::size_t e = 0; e < numMoving; ++e) {
      const LeafCoordinate& leaf = leaves[representative[e]];
      c[e] = TestPeer::muByTree(chain, leaf.tree)[leaf.node] -
             mu0[leaf.tree][leaf.node];
      appliedSum += c[e] - previous[e];
    }
    for (const LeafCoordinate& leaf : leaves) {
      double moved = TestPeer::muByTree(chain, leaf.tree)[leaf.node] -
                     mu0[leaf.tree][leaf.node];
      if (!leaf.moves) {
        heldStill &= moved == 0.0;
        continue;
      }
      std::size_t e = static_cast<std::size_t>(
        std::find(movingTrees.begin(), movingTrees.end(), leaf.tree) -
        movingTrees.begin());
      worstUniform = worse(worstUniform, std::fabs(moved - c[e]));
    }
    // an empty leaf, a sitting-out tree's every leaf and a stale tree's hold
    for (std::size_t t = 0; t < levelTrees; ++t) {
      const Tree& tree = chain.treeInForest(0, t);
      std::vector<std::int32_t> bottoms;
      tree.fillBottom(0, bottoms);
      bool treeMoves = std::find(movingTrees.begin(), movingTrees.end(), t) !=
                       movingTrees.end();
      for (std::int32_t b : bottoms)
        if (!treeMoves || tree.leafIsEmpty(b))
          heldStill &= TestPeer::muByTree(chain, t)[b] == mu0[t][b];
    }
    worstShift = worse(worstShift, std::fabs(S - rho * appliedSum));
    const std::vector<double>& now = TestPeer::totalFitsInForest(chain, 0);
    const double* working = TestPeer::workingResponse(chain);
    for (std::size_t i = 0; i < n; ++i) {
      worstTotal = worse(worstTotal, std::fabs(now[i] - totals[i] - S / rho));
      worstGap = worse(worstGap, std::fabs(working[i] - now[i] - gap0[i]));
      worstOffset = worse(worstOffset, std::fabs(offsetBuffer[i] - offset[i] -
                                                 host.eta(i)));
    }
    if (logistic) {
      latentsHeld &= std::memcmp(TestPeer::latents(chain), latents.data(),
                                 n * sizeof(double)) == 0;
      const double* inForce = TestPeer::offset(chain);
      for (std::size_t i = 0; i < n; ++i) {
        double ratio = kappa[i] / latents[i];
        double ulp = std::numeric_limits<double>::epsilon() *
                     std::max({std::fabs(ratio), std::fabs(inForce[i]),
                               std::numeric_limits<double>::min()});
        worstWorkingUlps = worse(
          worstWorkingUlps, std::fabs(working[i] - (ratio - inForce[i])) / ulp);
        double moved = now[i] + inForce[i];
        worstPsi = worse(worstPsi, std::fabs(moved - psi[i]) /
                                     std::max(1.0, std::fabs(psi[i])));
        psi[i] = moved;
      }
      double moved = response.logLikelihoodAtScaledFits(now.data(), nullptr,
                                                        1.0);
      worstLogLikelihood =
        worse(worstLogLikelihood,
              std::fabs(moved - logLikelihood) / std::fabs(logLikelihood));
      logLikelihood = moved;
    }
    totals = now;
    previous = c;
    std::vector<double> h(H);
    for (std::size_t e = 0; e < numMoving; ++e) h[e] = c[e];
    for (std::size_t g = 1; g < G; ++g)
      h[numMoving + g - 1] = host.blocks[g].taken;
    for (std::size_t f = 0; f < functionals.size(); ++f) {
      double value = 0.0;
      for (std::size_t j = 0; j < H; ++j) value += functionals[f][j] * h[j];
      moments[f].add(value);
    }
  }
  std::snprintf(what, sizeof what, "%s: every call draws, the offset lowered "
                "where the chain borrows it", spec.label);
  check(everyCallDone && TestPeer::offset(chain) == offsetBuffer.data(), what);
  std::snprintf(what, sizeof what, "%s: block 0's cumulative d is rho 1'c "
                "less the other blocks'", spec.label);
  double expectTaken = rho * std::accumulate(c.begin(), c.end(), 0.0);
  for (std::size_t g = 1; g < G; ++g) expectTaken -= host.blocks[g].taken;
  check(std::fabs(host.blocks[0].taken - expectTaken) < 1e-9, what);
  std::snprintf(what, sizeof what, "%s: an empty leaf, a stale tree and a "
                "tree sitting out hold their values exactly", spec.label);
  check(heldStill, what);
  std::snprintf(what, sizeof what, "%s: a tree's occupied leaves move together "
                "(worst %.3g)", spec.label, worstUniform);
  check(worstUniform < 1e-9, what);
  std::snprintf(what, sizeof what, "%s: the shift returned is rho times the "
                "sum applied (worst %.3g)", spec.label, worstShift);
  check(worstShift < 1e-12, what);
  std::snprintf(what, sizeof what, "%s: totalFits moves by that sum on every "
                "row (worst %.3g)", spec.label, worstTotal);
  check(worstTotal < 1e-12, what);
  std::snprintf(what, sizeof what, "%s: the working response less totalFits "
                "holds on every row (worst %.3g)", spec.label, worstGap);
  check(worstGap < 1e-9, what);
  std::snprintf(what, sizeof what, "%s: the offset tracks the effects the "
                "larger sampler lowered (worst %.3g)", spec.label, worstOffset);
  check(worstOffset < 1e-9, what);
  if (logistic) {
    std::snprintf(what, sizeof what, "%s: no call draws or moves a latent",
                  spec.label);
    check(latentsHeld, what);
    std::snprintf(what, sizeof what, "%s: the working response is kappa / "
                  "omega less the offset in force on every row (worst %.3g "
                  "ulps)", spec.label, worstWorkingUlps);
    check(worstWorkingUlps <= 4.0, what);
    std::snprintf(what, sizeof what, "%s: totalFits plus the offset holds on "
                  "every row (worst %.3g relative)", spec.label, worstPsi);
    check(worstPsi < 1e-12, what);
    std::snprintf(what, sizeof what, "%s: the log-likelihood holds (worst "
                  "%.3g relative)", spec.label, worstLogLikelihood);
    check(worstLogLikelihood < 1e-12, what);
    printf("ok: shared level orbit, %s, latents held (working response %.3g "
           "ulps, log-odds %.3g, log-likelihood %.3g relative)\n", spec.label,
           worstWorkingUlps, worstPsi, worstLogLikelihood);
  }

  double worstMeanZ = 0.0, worstVarianceZ = 0.0;
  for (std::size_t f = 0; f < functionals.size(); ++f) {
    double target = 0.0, variance = 0.0;
    for (std::size_t a = 0; a < H; ++a) {
      target += functionals[f][a] * mean[a];
      for (std::size_t b = 0; b < H; ++b)
        variance += functionals[f][a] * covariance[a * H + b] *
                    functionals[f][b];
    }
    double meanZ, varianceZ;
    moments[f].score(target, variance, orbitCalls, meanZ, varianceZ);
    worstMeanZ = worse(worstMeanZ, meanZ);
    worstVarianceZ = worse(worstVarianceZ, varianceZ);
  }
  std::snprintf(what, sizeof what, "%s: c, 1'c and d match the orbit's mean "
                "(worst z %.3g over %zu quantities)", spec.label, worstMeanZ,
                functionals.size());
  check(worstMeanZ < orbitBound, what);
  std::snprintf(what, sizeof what, "%s: and its variances (worst %.3g sds)",
                spec.label, worstVarianceZ);
  check(worstVarianceZ < orbitBound, what);

  // the caches are the leaves' before and after a following sweep, whose end
  // asserts it too
  bool gathered = true;
  for (std::size_t i = 0; i < n; ++i) {
    double gather = 0.0;
    for (std::size_t t = 0; t < levelTrees; ++t)
      gather += TestPeer::muByTree(chain, t)[TestPeer::leafOf(chain, t)[i]];
    gathered &= std::fabs(gather - totals[i]) <= 1e-9 * (1.0 + std::fabs(gather));
  }
  sampler.run(0, 1, none);
  std::snprintf(what, sizeof what, "%s: totalFits is the leaves' sum, and a "
                "sweep follows", spec.label);
  check(gathered && TestPeer::leafOfStale(chain, staleTree < levelTrees
                                                   ? staleTree : 0) == 0,
        what);
  printf("ok: shared level orbit, %s (%zu moving trees, rho %.3g, mean z "
         "%.3g, variance %.3g sds)\n", spec.label, numMoving, rho, worstMeanZ,
         worstVarianceZ);
  ext_rng_destroy(chainRng);
  ext_rng_destroy(hostRng);
}

// ---- precision 0 -------------------------------------------------------------

/// A flat factor: the cumulative S / rho over the calls is drawn from the
/// forest's own N(M, V), the sums of the per-tree m_t and v_t read off the
/// start from the leaf prior's definition.
void runFlatFactorCase() {
  const std::size_t n = levelN, p = 2;
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
    x[n + i] = static_cast<double>((i * 11) % n) / static_cast<double>(n);
    y[i] = 3.0 * x[i] - std::sin(5.0 * x[n + i]) +
           0.2 * std::cos(static_cast<double>(3 * i));
  }
  SamplerOptions options;
  options.numTrees = levelTrees;
  options.levelGibbs = LevelGibbsMode::off;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261211u);
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  Results none;
  sampler.run(60, 0, none);
  auto& chain = sampler.chain(0);
  const double rho = chain.fitScale();
  const double sd = TestPeer::leafScale(chain, 0) / TestPeer::forestK(chain);
  double M = 0.0, V = 0.0;
  for (std::size_t t = 0; t < levelTrees; ++t) {
    const Tree& tree = chain.treeInForest(0, t);
    std::vector<std::int32_t> bottoms;
    tree.fillBottom(0, bottoms);
    double leafCount = 0.0, leafSum = 0.0;
    for (std::int32_t b : bottoms) {
      if (tree.leafIsEmpty(b)) continue;
      leafCount += 1.0;
      leafSum += TestPeer::muByTree(chain, t)[b];
    }
    M -= leafSum / leafCount;
    V += sd * sd / leafCount;
  }
  std::vector<double> buffer(n);
  Moments moments;
  double total = 0.0;
  bool done = true;
  for (std::size_t call = 0; call < orbitCalls; ++call) {
    double S = 0.0;
    done &= chain.drawSharedLevelShift(0.0, 0.0, buffer.data(), &S) ==
            LevelShiftOutcome::done;
    total += S / rho;
    moments.add(total);
  }
  double meanZ, varianceZ;
  moments.score(M, V, orbitCalls, meanZ, varianceZ);
  char what[160];
  std::snprintf(what, sizeof what, "shared level, precision 0: the total "
                "matches the forest's N(M, V) (mean z %.3g, variance %.3g "
                "sds)", meanZ, varianceZ);
  check(done && meanZ < orbitBound && varianceZ < orbitBound, what);
  printf("ok: shared level, precision 0 (mean z %.3g, variance %.3g sds)\n",
         meanZ, varianceZ);
  ext_rng_destroy(rng);
}

// ---- k at its ends -----------------------------------------------------------

/// At k = +Inf every leaf's prior sd is 0, at k = 0 it is infinite, and at a
/// finite k past about 1.34e154 leaf scales its square underflows, so its
/// precision overflows: in each, no tree can move, and the move is done with
/// S = 0, nothing drawn and the state as it was, rather than refused. Then
/// the two bands below that. At 1.2e154 leaf scales each leaf's precision is
/// finite, about 0.8 DBL_MAX, and the sum over two or more leaves is not:
/// every such tree sits out and keeps its leaves, any single-leaf tree
/// moving. At 1.3e152 leaf scales no tree's precision sum overflows, and with
/// every leaf set to 1e5 each tree's precision-weighted sum does: every tree
/// sits out, and the move is again done with S = 0 and the state as it was.
void runExtremeKCase() {
  const std::size_t n = levelN, p = 2;
  std::vector<double> x(n * p), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
    x[n + i] = static_cast<double>((i * 11) % n) / static_cast<double>(n);
    y[i] = 3.0 * x[i] - std::sin(5.0 * x[n + i]);
  }
  SamplerOptions options;
  options.numTrees = levelTrees;
  options.levelGibbs = LevelGibbsMode::off;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261213u);
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &rng);
  Results none;
  sampler.run(20, 0, none);
  auto& chain = sampler.chain(0);
  const double leafScale = TestPeer::leafScale(chain, 0);
  std::vector<double> buffer(n);
  auto occupiedLeaves = [&](std::size_t t) {
    const Tree& tree = chain.treeInForest(0, t);
    std::vector<std::int32_t> bottoms, occupied;
    tree.fillBottom(0, bottoms);
    for (std::int32_t b : bottoms)
      if (!tree.leafIsEmpty(b)) occupied.push_back(b);
    return occupied;
  };
  auto heldStillAt = [&](double k) {
    TestPeer::forestK(chain) = k;
    SamplerStateData before, after;
    sampler.getState(before);
    double S = -7.0;
    bool held = chain.drawSharedLevelShift(1.0, 0.0, buffer.data(), &S) ==
                  LevelShiftOutcome::done &&
                S == 0.0;
    sampler.getState(after);
    return held && statesIdentical(before, after);
  };

  bool heldStill = true;
  for (double k : {std::numeric_limits<double>::infinity(), 0.0,
                   leafScale * 1e160})
    heldStill &= heldStillAt(k);
  check(heldStill, "shared level at k = Inf, 0 and 1e160 leaf scales: done "
                   "with S = 0 and the state as it was");

  // each leaf's precision finite, a tree's sum over two or more not
  TestPeer::forestK(chain) = leafScale * 1.2e154;
  std::vector<std::vector<double>> muBefore(levelTrees);
  std::size_t numSatOut = 0;
  for (std::size_t t = 0; t < levelTrees; ++t)
    muBefore[t] = TestPeer::muByTree(chain, t);
  double S = -7.0;
  bool sumBand = chain.drawSharedLevelShift(1.0, 0.0, buffer.data(), &S) ==
                   LevelShiftOutcome::done &&
                 std::isfinite(S);
  for (std::size_t t = 0; t < levelTrees; ++t) {
    if (occupiedLeaves(t).size() < 2) continue;
    ++numSatOut;
    sumBand &= TestPeer::muByTree(chain, t) == muBefore[t];
  }
  char what[200];
  std::snprintf(what, sizeof what, "shared level at 1.2e154 leaf scales: "
                "done, and the %zu trees of two or more leaves, whose "
                "precision sums overflow, keep their leaves", numSatOut);
  check(sumBand && numSatOut > 0, what);

  // every precision sum finite, every precision-weighted sum not
  for (std::size_t t = 0; t < levelTrees; ++t)
    for (std::int32_t b : occupiedLeaves(t))
      TestPeer::muByTree(chain, t)[static_cast<std::size_t>(b)] = 1e5;
  check(heldStillAt(leafScale * 1.3e152),
        "shared level at 1.3e152 leaf scales, every leaf 1e5: the weighted "
        "sums overflow, and the move is done with S = 0 and the state as it "
        "was");
  printf("ok: shared level, k at its ends and the overflow bands (%zu of %zu "
         "trees past the precision sum)\n", numSatOut, levelTrees);
  ext_rng_destroy(rng);
}

// ---- statuses, through the flat C API's view --------------------------------

/// What the view's caller passes and what it got back.
struct StatusProbe {
  double precision = 1.0, location = 0.0, shift = -7.0;
  int status = 1;
};

int callSharedLevelShift(void* context, dbarts_chain_view* view, std::size_t,
                         int) {
  StatusProbe& probe = *static_cast<StatusProbe*>(context);
  probe.status = view->drawSharedLevelShift(view, probe.precision,
                                            probe.location, &probe.shift);
  return 0;
}

/// Calls the move once on chain 0 of \p sampler through the registered
/// view, outside a run as a hook call is outside its chain's sweep, and
/// returns the status. untouched says whether the state - trees, leaves,
/// latents, generator - the chain's offset, its buffer and the shift are as
/// they were.
template <typename S>
int viewStatus(S& sampler, double precision, double location,
               bool& untouched) {
  std::size_t n = sampler.data().numObservations;
  ShippedSweepHook hook;
  StatusProbe probe;
  probe.precision = precision;
  probe.location = location;
  hook.set(&callSharedLevelShift, &probe, sampler.numChains(), n);
  std::fill(hook.chainOffsets[0].begin(), hook.chainOffsets[0].end(), -3.0);
  SweepHook engine = hook.prepareRun(sampler.numChains(), n, false);
  SamplerStateData before, after;
  sampler.getState(before);
  const double* offset = sampler.chain(0).offset();
  engine.fn(engine.context, sampler.chain(0), 0, 0, false);
  sampler.getState(after);
  bool bufferHeld = true;
  for (double value : hook.chainOffsets[0]) bufferHeld &= value == -3.0;
  untouched = statesIdentical(before, after) &&
              sampler.chain(0).offset() == offset && bufferHeld &&
              probe.shift == -7.0;
  return probe.status;
}

void runStatusCases() {
  const std::size_t n = 60, p = 2;
  std::vector<double> x(n * p), y(n), yBinary(n), z(n), yRange(n), yCount(n),
    yOrdinal(n), survivalStatus(n);
  std::vector<int> counts(3 * n, 0), categoryTrials(n, 1);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
    x[n + i] = static_cast<double>((i * 11) % n) / static_cast<double>(n);
    y[i] = 2.0 * x[i] + std::sin(6.0 * x[n + i]);
    yBinary[i] = y[i] > 1.0 ? 1.0 : 0.0;
    yCount[i] = static_cast<double>(i % 4);
    yOrdinal[i] = static_cast<double>(1 + i % 3);
    survivalStatus[i] = i % 5 == 0 ? 0.0 : 1.0;
    counts[(i % 3) * n + i] = 1;
    z[i] = i % 2 == 0 ? 1.0 : 0.0;
    // range exactly 4 and no offset, so rho is 4
    yRange[i] = 4.0 * static_cast<double>((i * 7) % n) /
                static_cast<double>(n - 1);
  }
  yRange[0] = 0.0;
  yRange[1] = 4.0;
  std::vector<ext_rng*> rngs;
  auto newRng = [&](std::uint32_t seed) {
    ext_rng* r = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(r, seed);
    rngs.push_back(r);
    return r;
  };
  const double* noWeights = nullptr;
  Results none;
  char what[200];
  auto expectRefused = [&](auto& sampler, const char* label, int expected,
                           double precision = 1.0, double location = 0.0) {
    sampler.run(3, 0, none);
    bool untouched = false;
    int status = viewStatus(sampler, precision, location, untouched);
    std::snprintf(what, sizeof what, "shared level status, %s: %d with "
                  "nothing drawn or touched", label, expected);
    check(status == expected && untouched, what);
  };
  // a move that runs writes its shift and the chain's own buffer, from the
  // chain's offset (none, so 0) and not from what the buffer held
  auto expectMoved = [&](auto& sampler, const char* label) {
    sampler.run(1, 0, none);
    ShippedSweepHook hook;
    StatusProbe probe;
    hook.set(&callSharedLevelShift, &probe, 1, n);
    SweepHook engine = hook.prepareRun(1, n, false);
    std::fill(hook.chainOffsets[0].begin(), hook.chainOffsets[0].end(), -3.0);
    engine.fn(engine.context, sampler.chain(0), 0, 0, false);
    bool lowered = sampler.chain(0).offset() == hook.chainOffsets[0].data();
    for (double value : hook.chainOffsets[0])
      lowered &= value == -probe.shift;
    std::snprintf(what, sizeof what, "shared level status, %s: on success "
                  "the shift is written and the chain borrows its lowered "
                  "offset", label);
    check(probe.status == DBARTS_OK && probe.shift != 0.0 && lowered, what);
  };
  SamplerOptions options;
  options.numTrees = 5;

  {
    AmplitudeSpec spec;
    spec.forests.resize(1);
    spec.forests[0].forest.numTrees = 5;
    ext_rng* r = newRng(11u);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, noWeights, nullptr,
                                1.0, 3.0, 0.37804942330213542, options, spec,
                                &r);
    expectRefused(sampler, "a combiner over one forest", DBARTS_UNSUPPORTED);
  }
  {
    AmplitudeSpec spec;
    spec.mu.numTrees = 5;
    spec.tau.numTrees = 4;
    spec.z = z.data();
    ext_rng* r = newRng(12u);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, noWeights, nullptr,
                                1.0, 3.0, 0.37804942330213542, options, spec,
                                &r);
    expectRefused(sampler, "two forests", DBARTS_UNSUPPORTED);
  }
  const std::size_t covariates[] = {0};
  SamplerOptions linear = options;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  {
    ext_rng* r = newRng(13u);
    Sampler<LinearGaussianLeaf> sampler(x.data(), y.data(), n, p, noWeights,
                                        nullptr, ResponseFamily::gaussian, 1.0,
                                        3.0, 0.37804942330213542, linear, &r);
    expectRefused(sampler, "a linear leaf", DBARTS_UNSUPPORTED);
    // the arguments are refused before the sampler is asked
    expectRefused(sampler, "a linear leaf, location Inf",
                  DBARTS_INVALID_ARGUMENT, 1.0,
                  std::numeric_limits<double>::infinity());
    expectRefused(sampler, "a linear leaf, precision Inf",
                  DBARTS_INVALID_ARGUMENT,
                  std::numeric_limits<double>::infinity());
  }
  {
    SamplerOptions gp = linear;
    gp.gpMaxLeafSize = 100;
    ext_rng* r = newRng(14u);
    Sampler<GPGaussianLeaf> sampler(x.data(), y.data(), n, p, noWeights,
                                    nullptr, ResponseFamily::gaussian, 1.0,
                                    3.0, 0.37804942330213542, gp, &r);
    expectRefused(sampler, "a gp leaf", DBARTS_UNSUPPORTED);
  }
  {
    SamplerOptions variance = options;
    variance.numVarianceTrees = 3;
    ext_rng* r = newRng(15u);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, noWeights, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, variance, &r);
    expectRefused(sampler, "a variance forest", DBARTS_UNSUPPORTED);
  }
  {
    ext_rng* r = newRng(16u);
    Sampler<ConstantGaussianLeaf, float> sampler(
      x.data(), y.data(), n, p, noWeights, nullptr, ResponseFamily::gaussian,
      1.0, 3.0, 0.37804942330213542, options, &r);
    expectMoved(sampler, "fp32 residual storage");
  }
  {
    SamplerOptions student = options;
    student.residualDf = 5.0;
    ext_rng* r = newRng(17u);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, noWeights, nullptr,
                                ResponseFamily::gaussian, 1.0, 3.0,
                                0.37804942330213542, student, &r);
    expectRefused(sampler, "Student-t errors", DBARTS_UNSUPPORTED);
  }
  {
    ext_rng* r = newRng(18u);
    ConstantLeafSampler sampler(x.data(), yBinary.data(), n, p, noWeights,
                                nullptr, ResponseFamily::logistic, 1.0, 3.0,
                                0.37804942330213542, options, &r);
    expectMoved(sampler, "logistic");
  }
  // the latent families whose working response the move has not been
  // derived for, and a multinomial chain, whose family is logistic too
  {
    SamplerOptions nbinom = options;
    nbinom.shape = 2.5;
    ext_rng* r = newRng(20u);
    ConstantLeafSampler sampler(x.data(), yCount.data(), n, p, noWeights,
                                nullptr, ResponseFamily::nbinom, 1.0, 3.0,
                                0.37804942330213542, nbinom, &r);
    expectRefused(sampler, "negative binomial", DBARTS_UNSUPPORTED);
  }
  {
    SamplerOptions ordinal = options;
    ordinal.numCategories = 3;
    ext_rng* r = newRng(21u);
    ConstantLeafSampler sampler(x.data(), yOrdinal.data(), n, p, noWeights,
                                nullptr, ResponseFamily::ordinal, 1.0, 3.0,
                                0.37804942330213542, ordinal, &r);
    expectRefused(sampler, "ordinal", DBARTS_UNSUPPORTED);
  }
  {
    SamplerOptions aft = options;
    aft.survivalStatus = survivalStatus.data();
    ext_rng* r = newRng(22u);
    ConstantLeafSampler sampler(x.data(), y.data(), n, p, noWeights, nullptr,
                                ResponseFamily::aft, 1.0, 3.0,
                                0.37804942330213542, aft, &r);
    expectRefused(sampler, "AFT", DBARTS_UNSUPPORTED);
  }
  {
    MultinomialSpec spec;
    spec.numCategories = 3;
    spec.counts = counts.data();
    spec.trials = categoryTrials.data();
    spec.forest.numTrees = 5;
    ext_rng* r = newRng(23u);
    ConstantLeafSampler sampler(x.data(), n, p, SamplerOptions(), spec, &r);
    expectRefused(sampler, "multinomial", DBARTS_UNSUPPORTED);
  }

  ext_rng* r = newRng(19u);
  ConstantLeafSampler sampler(x.data(), yRange.data(), n, p, noWeights,
                              nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, &r);
  check(sampler.chain(0).fitScale() == 4.0, "shared level status: rho is 4");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  expectRefused(sampler, "precision -1", DBARTS_INVALID_ARGUMENT, -1.0);
  expectRefused(sampler, "precision NaN", DBARTS_INVALID_ARGUMENT, nan);
  expectRefused(sampler, "precision Inf", DBARTS_INVALID_ARGUMENT, inf);
  expectRefused(sampler, "location NaN", DBARTS_INVALID_ARGUMENT, 1.0, nan);
  expectRefused(sampler, "location Inf", DBARTS_INVALID_ARGUMENT, 1.0, inf);
  // finite, but times rho^2 past DBL_MAX
  expectRefused(sampler, "precision 1e308 at rho 4", DBARTS_INVALID_ARGUMENT,
                1e308, 1.0);

  // no tree eligible: every map marked for rebuild, as after a prior draw;
  // the arguments are refused before the trees are read
  {
    for (std::size_t t = 0; t < options.numTrees; ++t)
      TestPeer::markLeafOfStale(sampler.chain(0), t);
    bool untouched = false;
    int status = viewStatus(sampler, 1.0, inf, untouched);
    check(status == DBARTS_INVALID_ARGUMENT && untouched,
          "shared level status, no tree eligible, location Inf: -2 with "
          "nothing drawn or touched");
    status = viewStatus(sampler, inf, 0.0, untouched);
    check(status == DBARTS_INVALID_ARGUMENT && untouched,
          "shared level status, no tree eligible, precision Inf: -2 with "
          "nothing drawn or touched");
    ShippedSweepHook hook;
    StatusProbe probe;
    hook.set(&callSharedLevelShift, &probe, 1, n);
    SweepHook engine = hook.prepareRun(1, n, false);
    SamplerStateData before, after;
    sampler.getState(before);
    engine.fn(engine.context, sampler.chain(0), 0, 0, false);
    sampler.getState(after);
    check(probe.status == DBARTS_OK && probe.shift == 0.0 &&
            statesIdentical(before, after),
          "shared level status, no tree eligible: 0 with S = 0 and nothing "
          "drawn");
  }
  expectMoved(sampler, "gaussian");
  for (ext_rng* generator : rngs) ext_rng_destroy(generator);
  printf("ok: shared level statuses through the view\n");
}

// ---- threads ---------------------------------------------------------------

/// One larger sampler per chain, each with its own generator, so its draws do
/// not depend on which thread runs the chain.
struct HookedHosts {
  std::vector<Host> hosts;
  std::vector<double> shifts;  // per chain, the last S
  int failures = 0;
};

int lowerHostLevel(void* context, dbarts_chain_view* view, std::size_t,
                   int isBurnIn) {
  HookedHosts& hooked = *static_cast<HookedHosts*>(context);
  if (isBurnIn) return 0;
  Host& host = hooked.hosts[view->chainIndex];
  double precision, location, S;
  host.factor(precision, location);
  if (view->drawSharedLevelShift(view, precision, location, &S) != DBARTS_OK) {
    ++hooked.failures;
    return -1;
  }
  host.lower(S);
  hooked.shifts[view->chainIndex] = S;
  return 0;
}

std::vector<double> hookedRunDraws(std::size_t numThreads,
                                   std::vector<double>& shifts) {
  const std::size_t n = levelN, p = 2, numChains = 4;
  std::vector<double> x(n * p), y(n), slope(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
    x[n + i] = static_cast<double>((i * 11) % n) / static_cast<double>(n);
    slope[i] = x[i] - 0.5;
    y[i] = 2.0 * x[i] + std::cos(4.0 * x[n + i]);
  }
  SamplerOptions options;
  options.numTrees = levelTrees;
  options.numChains = numChains;
  options.numThreads = numThreads;
  std::vector<ext_rng*> chainRngs(numChains), hostRngs(numChains);
  HookedHosts hooked;
  for (std::size_t c = 0; c < numChains; ++c) {
    chainRngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    hostRngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(chainRngs[c], 501u + static_cast<std::uint32_t>(c));
    ext_rng_setSeed(hostRngs[c], 601u + static_cast<std::uint32_t>(c));
    hooked.hosts.emplace_back(slope, hostRngs[c]);
  }
  hooked.shifts.assign(numChains, 0.0);
  ConstantLeafSampler sampler(x.data(), y.data(), n, p, nullptr, nullptr,
                              ResponseFamily::gaussian, 1.0, 3.0,
                              0.37804942330213542, options, chainRngs.data());
  ShippedSweepHook hook;
  hook.set(&lowerHostLevel, &hooked, numChains, n);
  SweepHook engine = hook.prepareRun(numChains, n, false);
  const std::size_t numSamples = 20;
  std::vector<double> train(numChains * numSamples * n);
  Results results;
  results.trainingFits = train.data();
  sampler.run(10, numSamples, results, {}, engine);
  shifts = hooked.shifts;
  check(hooked.failures == 0, "shared level threads: every call succeeds");
  for (std::size_t c = 0; c < numChains; ++c) {
    ext_rng_destroy(chainRngs[c]);
    ext_rng_destroy(hostRngs[c]);
  }
  return train;
}

void runThreadCase() {
  std::vector<double> shiftsOne, shiftsTwo;
  std::vector<double> one = hookedRunDraws(1, shiftsOne);
  std::vector<double> two = hookedRunDraws(2, shiftsTwo);
  bool moved = true;
  for (double S : shiftsOne) moved &= S != 0.0;
  check(moved && sameBits(one, two) && sameBits(shiftsOne, shiftsTwo),
        "shared level threads: a hooked run's draws and shifts at one and two "
        "threads are equal to the bit");
  printf("ok: shared level, four chains at one and two threads\n");
}

}  // namespace

void runLevelShiftTests() {
  OrbitCase gaussian{"gaussian"};
  gaussian.weighted = gaussian.masked = gaussian.blocked = gaussian.emptyLeaf =
    gaussian.stale = true;
  gaussian.seed = 7001u;
  runOrbitCase<ConstantGaussianLeaf>(gaussian);
  OrbitCase single = gaussian;
  single.label = "gaussian, single residual";
  single.seed = 7008u;
  runOrbitCase<ConstantGaussianLeaf, float>(single);
  OrbitCase probit{"probit"};
  probit.family = ResponseFamily::probit;
  probit.emptyLeaf = probit.stale = true;
  probit.seed = 7002u;
  runOrbitCase<ConstantGaussianLeaf>(probit);
  OrbitCase monotone{"monotone, no empty leaf"};
  monotone.seed = 7003u;
  runOrbitCase<MonotoneConstantGaussianLeaf>(monotone);
  OrbitCase monotoneEmpty{"monotone, an empty leaf"};
  monotoneEmpty.emptyLeaf = true;
  monotoneEmpty.seed = 7004u;
  runOrbitCase<MonotoneConstantGaussianLeaf>(monotoneEmpty);
  OrbitCase logistic{"logistic"};
  logistic.family = ResponseFamily::logistic;
  logistic.weighted = logistic.masked = logistic.blocked = logistic.emptyLeaf =
    logistic.stale = true;
  logistic.seed = 7005u;
  runOrbitCase<ConstantGaussianLeaf>(logistic);
  OrbitCase binomial{"logistic, binomial"};
  binomial.family = ResponseFamily::logistic;
  binomial.binomial = binomial.weighted = true;
  binomial.seed = 7006u;
  runOrbitCase<ConstantGaussianLeaf>(binomial);
  OrbitCase monotoneLogistic{"logistic, monotone, no empty leaf"};
  monotoneLogistic.family = ResponseFamily::logistic;
  monotoneLogistic.seed = 7007u;
  runOrbitCase<MonotoneConstantGaussianLeaf>(monotoneLogistic);
  runFlatFactorCase();
  runExtremeKCase();
  runStatusCases();
  runThreadCase();
}
