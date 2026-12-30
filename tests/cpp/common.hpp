#ifndef TESTS_CPP_COMMON_HPP
#define TESTS_CPP_COMMON_HPP

// Shared includes and fixtures for the component tests that need the full
// engine stack (data/tree/model/moves/chain/sampler/facade); test_data.cpp
// and test_tree.cpp stay off this header on purpose, so a touch to e.g.
// chain.hpp or sampler.hpp does not force them to recompile.

#include "assert.hpp"
#include "rowed_tree.hpp"
#include "test_peer.hpp"

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <misc/simd.h>
#include <external/random.h>

#include "engine.hpp"

using namespace bartcore;

// A storage-aware snapshot of a store's training codes: codeAt over every
// cell, laid out column-major over ALL numPredictors columns, which is what
// an index of j * numObservations + i means. train.codes packs the DENSELY
// stored columns only, and codeOffsets is a running cursor over those, so a
// snapshot taken off it cannot see a rank-stored column change and its
// per-column offsets are not j * numObservations on a mixed store.
inline std::vector<xint_t> storageDigest(const ColumnStore& data) {
  std::vector<xint_t> digest(data.numObservations * data.numPredictors);
  for (std::size_t j = 0; j < data.numPredictors; ++j)
    for (std::size_t i = 0; i < data.numObservations; ++i)
      digest[j * data.numObservations + i] =
        static_cast<xint_t>(data.codeAt(j, i));
  return digest;
}

// Leaves of `tree` that hold rows and none of positive weight: legal under the
// membership rule, and what a weight-counting rule would never let a move or a
// prior draw produce.
// `leafOf` has the leaf of each row.
inline std::size_t
countWeightlessLeaves(const Tree& tree, const std::vector<std::int32_t>& leafOf,
                      const double* weights) {
  std::vector<std::int32_t> bottoms;
  tree.fillBottom(0, bottoms);
  std::size_t weightless = 0;
  for (std::int32_t b : bottoms) {
    const std::vector<index_t> rows = rowsUnder(tree, leafOf, b);
    bool anyWeight = false;
    for (index_t i : rows) anyWeight = anyWeight || weights[i] > 0.0;
    weightless += !rows.empty() && !anyWeight ? 1 : 0;
  }
  return weightless;
}

// A poll that tallies its charges and asks to stop at the charge numbered
// stopAt (never at 0).
struct TallyPoll {
  long charged = 0, calls = 0, stopAt = 0;
  bool charge(long draws) {
    charged += draws;
    return ++calls == stopAt;
  }
};

// A generator at the same position as `rng`, for a reference arm.
inline ext_rng* cloneRng(const ext_rng* rng) {
  ext_rng* copy = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  std::vector<unsigned char> state(ext_rng_getSerializedStateLength(rng));
  ext_rng_writeSerializedState(rng, state.data());
  ext_rng_readSerializedState(copy, state.data());
  return copy;
}

// Advance both generators past the kernel under test and compare the streams
// they leave behind: identical tails prove identical consumption, which is
// what a skipped (rather than drawn-and-discarded) latent buys.
inline bool rngStreamsAgree(ext_rng* a, ext_rng* b, int numDraws = 32) {
  for (int j = 0; j < numDraws; ++j)
    if (ext_rng_simulateContinuousUniform(a) !=
        ext_rng_simulateContinuousUniform(b))
      return false;
  return true;
}

/// A draw, and how many uniforms it read.
struct ScriptedDraw {
  double value;
  std::size_t numRead;
};

/// A generator that gives listed uniforms, then a seeded stream's, and counts
/// what is read of it.
class ScriptedUniforms {
public:
  ScriptedUniforms() {
    ext_rng_userFunction uniform;
    uniform.f.stateful = &next;
    uniform.state = this;
    rng_ = ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uniform);
  }
  ~ScriptedUniforms() { ext_rng_destroy(rng_); }
  ScriptedUniforms(const ScriptedUniforms&) = delete;
  ScriptedUniforms& operator=(const ScriptedUniforms&) = delete;

  /// What \p simulate, a function of a generator and a parameter, draws at
  /// \p parameter from \p script and the stream after it, the same stream on
  /// every call.
  ScriptedDraw draw(double (*simulate)(ext_rng*, double), double parameter,
                    const std::vector<double>& script) {
    script_ = &script;
    numRead_ = 0;
    stream_ = 17u;
    const double value = simulate(rng_, parameter);
    return {value, numRead_};
  }

private:
  static double next(void* state) {
    ScriptedUniforms& self = *static_cast<ScriptedUniforms*>(state);
    const std::size_t i = self.numRead_++;
    if (i < self.script_->size()) return (*self.script_)[i];
    // splitmix64, which a small seed starts well
    std::uint64_t bits = self.stream_ += 0x9e3779b97f4a7c15u;
    bits = (bits ^ (bits >> 30)) * 0xbf58476d1ce4e5b9u;
    bits = (bits ^ (bits >> 27)) * 0x94d049bb133111ebu;
    return std::ldexp(static_cast<double>((bits ^ (bits >> 31)) >> 11), -53);
  }

  ext_rng* rng_;
  const std::vector<double>* script_ = nullptr;
  std::size_t numRead_ = 0;
  std::uint64_t stream_ = 0;
};

// PG(b, z) at a whole shape b as the sum of its units, lround(b) independent
// PG(1, z) draws: the reference whole rows drawn as units are held to.
inline double simulatePolyaGammaShape(ext_rng* rng, double b, double z) {
  long reps = std::lround(b);
  double omega = 0.0;
  for (long c = 0; c < reps; ++c)
    omega += ext_rng_simulatePolyaGamma(rng, z);
  return omega;
}

// Two draw vectors equal to the bit, NaN in the same place included: a
// heteroscedastic sampler records sigma as NaN, which == never equals.
inline bool sameBits(const std::vector<double>& a,
                     const std::vector<double>& b) {
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(),
                                   a.size() * sizeof(double)) == 0);
}

// A sweep hook over a callable taking (view, chain, sweep, isBurnIn) and
// returning whether to stop; the callable must outlive every run given it.
template <typename Body>
SweepHook sweepHookOf(Body& body) {
  return SweepHook{[](void* context, ChainView& chain, std::size_t chainIndex,
                      std::size_t sweepIndex, bool isBurnIn) -> int {
                     return (*static_cast<Body*>(context))(
                              chain, chainIndex, sweepIndex, isBurnIn)
                              ? 1 : 0;
                   },
                   &body};
}

// A canonical fingerprint of a tree's live structure alone (which nodes are
// split and on what), so a chain that MOVES can be told from one that only
// redraws its leaf parameters.
inline std::uint64_t treeStructureSignature(const Tree& tree) {
  std::vector<std::int32_t> subtree;
  tree.fillSubtree(0, subtree);
  std::uint64_t hash = 1469598103934665603ull;
  auto mix = [&hash](std::uint64_t value) {
    hash = (hash ^ value) * 1099511628211ull;
  };
  for (std::int32_t i : subtree) {
    const Node& node(tree.at(i));
    mix(node.isBottom() ? 0ull : 1ull);
    if (node.isBottom()) continue;
    mix(static_cast<std::uint64_t>(node.rule.variableIndex));
    mix(static_cast<std::uint64_t>(node.rule.splitIndex()));
  }
  return hash;
}

// The amplitude priors a chain hands its combiner, for a fixture that builds
// the combiner alone: each forest of the spec resolved by the calibration map
// as the chain resolves it. Such a fixture states multiples of the anchor or
// nothing, so no unit is read.
inline std::vector<ForestAmplitudePrior> amplitudePriors(
    const AmplitudeSpec& spec) {
  std::vector<ForestSpec> forests = expandForestSpecs(spec);
  std::vector<ForestAmplitudePrior> priors(forests.size());
  for (std::size_t f = 0; f < forests.size(); ++f)
    priors[f] = forestMapEntry(forests[f], forests[f].kind,
                               std::numeric_limits<double>::quiet_NaN(), 0.25,
                               1.0)
                  .amplitudePrior;
  return priors;
}

// The same with the second forest's coefficients under prior variance
// \p variance, which the map fixes at 1/2: a fixture that pins the
// combiner's conditional at another variance hands it in.
inline std::vector<ForestAmplitudePrior> amplitudePriors(
    const AmplitudeSpec& spec, double variance) {
  std::vector<ForestAmplitudePrior> priors = amplitudePriors(spec);
  priors[1].variance = variance;
  return priors;
}

// Structural round-trip gate for the state tests. With bitwise continuation
// dropped, a restored sampler must reconstruct the model - trees, leaf
// parameters, saved trees, latents, dart, rng - exactly, sigma to within the
// original-scale round trip. A flat split's payload (cut point or mask word)
// compares as its raw word; a leaf's compares to rounding, since a sampler
// that draws on from a restored state forms its total of the fits anew and so
// agrees with its source no closer.
bool sameFlatTrees(const std::vector<std::vector<FlatNode>>& a,
                   const std::vector<std::vector<FlatNode>>& b);
bool statesAgree(const SamplerStateData& a, const SamplerStateData& b);
// Every field of the two states, bit for bit: each chain's trees, leaf
// values, slopes, scalars, latents, generator and variance forest, its kept
// draws, and the sampler's grid, write position and missing-value columns.
bool statesIdentical(const SamplerStateData& a, const SamplerStateData& b);
// The part of that which is the kept draws and where the next one goes.
bool keptDrawsIdentical(const SamplerStateData& a, const SamplerStateData& b);

// Gate (a): a state re-captured from the restored sampler reproduces the
// saved one, so restore reconstructs the model, not the accumulation history.
template <typename S>
static void checkStructuralRoundTrip(const SamplerStateData& saved,
                                     S& restored, const char* label) {
  SamplerStateData reState;
  restored.getState(reState);
  check(statesAgree(saved, reState), label);
}

// Whether two reads of a sampler's state are one sampler: its chains,
// generators, latents and kept draws (statesAgree), its cut grid, its
// store's write position and the columns that can hold a missing value.
static inline bool samplerStatesAgree(const SamplerStateData& a,
                                      const SamplerStateData& b) {
  return statesAgree(a, b) && a.cutPoints == b.cutPoints &&
         a.cutMass == b.cutMass && a.currentSampleNum == b.currentSampleNum &&
         a.recordedDraws == b.recordedDraws &&
         a.missingColumns == b.missingColumns;
}
// Installs a state without force and then with it, and returns whether the
// two answers are one: the unforced call takes the state exactly when the
// forced install reports nothing altered, and then leaves the sampler the
// forced install does; it declines exactly when the forced install reports a
// repair; and a state one form refuses the other refuses. A call that does
// not install leaves the sampler as it was. Every flag is preset to the
// answer that would hide a call never writing it. installed and altered
// report the forced call.
template <typename S>
static bool verdictMatchesInstall(S& sampler, const SamplerStateData& state,
                                  const double* currentPredictors,
                                  bool& installed, bool& altered) {
  SamplerStateData before, unforced, forced;
  sampler.getState(before);
  bool notClean = false;
  bool took = sampler.setState(state, currentPredictors, nullptr,
                               keepStoreCapacity, false, &notClean);
  sampler.getState(unforced);
  bool untouched = took || samplerStatesAgree(before, unforced);
  altered = !notClean;
  installed = sampler.setState(state, currentPredictors, &altered);
  sampler.getState(forced);
  if (!installed)
    return !took && !notClean && !altered &&
           samplerStatesAgree(before, forced);
  if (took)
    return !notClean && !altered && samplerStatesAgree(unforced, forced);
  return untouched && notClean && altered;
}
// Installs a state both ways (verdictMatchesInstall) and holds the answer to
// the one named: installed as stored, or declined without force and repaired
// with it.
template <typename S>
static bool restoresWithStatus(S& sampler, const SamplerStateData& state,
                               const double* currentPredictors, bool expected) {
  bool installed = false, altered = !expected;
  return verdictMatchesInstall(sampler, state, currentPredictors, installed,
                               altered) &&
         installed && altered == expected;
}
template <typename S>
static bool restoresExactly(S& sampler, const SamplerStateData& state,
                            const double* currentPredictors = nullptr) {
  return restoresWithStatus(sampler, state, currentPredictors, false);
}
template <typename S>
static bool restoresAltered(S& sampler, const SamplerStateData& state,
                            const double* currentPredictors = nullptr) {
  return restoresWithStatus(sampler, state, currentPredictors, true);
}
// Whether an install without force declines a state as not clean and leaves
// the sampler as it was. The flag is preset down, so a refusal fails.
template <typename S>
static bool declinesUntouched(S& sampler, const SamplerStateData& state,
                              const double* currentPredictors = nullptr) {
  SamplerStateData before, after;
  sampler.getState(before);
  bool notClean = false;
  bool installed =
    sampler.setState(state, currentPredictors, nullptr,
                     keepStoreCapacity, false, &notClean);
  sampler.getState(after);
  return !installed && notClean && samplerStatesAgree(before, after);
}
// Whether both forms of an install refuse a state, without a verdict, and
// leave the sampler as it was. The flag is preset up, so a decline fails.
template <typename S>
static bool refusesUntouched(S& sampler, const SamplerStateData& state,
                             const double* currentPredictors = nullptr) {
  SamplerStateData before, after;
  sampler.getState(before);
  bool notClean = true;
  bool refused =
    !sampler.setState(state, currentPredictors) &&
    !sampler.setState(state, currentPredictors, nullptr,
                      keepStoreCapacity, false, &notClean) &&
    !notClean;
  sampler.getState(after);
  return refused && samplerStatesAgree(before, after);
}
// Whether an install without force takes a state, as one that needs no
// repair; the flag is preset up, so an install that never writes it fails.
template <typename S>
static bool installsClean(S& sampler, const SamplerStateData& state,
                          const double* currentPredictors = nullptr) {
  bool notClean = true;
  return sampler.setState(state, currentPredictors, nullptr,
                          keepStoreCapacity, false, &notClean) &&
         !notClean;
}
// A warm start made without force and then with it, each from the same
// sampler state, generators included, and whether the two answers are one:
// the unforced call takes the donor exactly when the forced install reports
// nothing altered, and then leaves the sampler the forced install does; it
// declines exactly when the forced install reports a change; and a donor one
// form refuses the other refuses, the same way. A call that does not install
// leaves the sampler as it was. Every flag is preset to the answer that
// would hide a call never writing it. The report agrees with altered: it
// holds a count or a flag exactly for an install that is, and a call that
// does not install leaves it empty. result, altered and report are the
// forced call's.
template <typename S>
static bool warmVerdictMatchesInstall(
    S& sampler, const SamplerStateData& donor,
    const std::vector<std::pair<std::size_t, int>>& map,
    const double* currentPredictors, WarmStartResult& result, bool& altered,
    const DonorLeafShape* donorLeaves = nullptr,
    WarmStartReport* report = nullptr,
    const DonorRelabeling* relabeling = nullptr) {
  SamplerStateData before, unforced, forced;
  sampler.getState(before);
  bool unforcedAltered = true;
  WarmStartReport first, second;
  WarmStartResult answer = sampler.installForests(
    donor, map, currentPredictors, false, &unforcedAltered, &first,
    donorLeaves, relabeling);
  sampler.getState(unforced);
  bool took = answer == WarmStartResult::ok;
  bool untouched = took || samplerStatesAgree(before, unforced);
  if (took && !sampler.setState(before, currentPredictors)) return false;
  altered = answer != WarmStartResult::declined;
  result = sampler.installForests(donor, map, currentPredictors, true,
                                  &altered, &second, donorLeaves, relabeling);
  sampler.getState(forced);
  if (report != nullptr) *report = second;
  if (result != WarmStartResult::ok)
    return answer == result && !unforcedAltered && !altered && untouched &&
           first.mean.empty() && second.mean.empty() &&
           samplerStatesAgree(before, forced);
  if (second.changed() != altered || second.mean.size() != map.size())
    return false;
  if (took)
    return !unforcedAltered && !altered && !first.changed() &&
           samplerStatesAgree(unforced, forced);
  return answer == WarmStartResult::declined && untouched &&
         !unforcedAltered && first.mean.empty() && altered;
}
// A donor both forms of a warm start take as it stands.
template <typename S>
static bool warmStartsClean(
    S& sampler, const SamplerStateData& donor,
    const std::vector<std::pair<std::size_t, int>>& map,
    const double* currentPredictors,
    const DonorRelabeling* relabeling = nullptr) {
  WarmStartResult result;
  bool altered;
  return warmVerdictMatchesInstall(sampler, donor, map, currentPredictors,
                                   result, altered, nullptr, nullptr,
                                   relabeling) &&
         result == WarmStartResult::ok && !altered;
}
// A donor a warm start declines without force and installs changed with it.
template <typename S>
static bool warmStartsAltered(
    S& sampler, const SamplerStateData& donor,
    const std::vector<std::pair<std::size_t, int>>& map,
    const double* currentPredictors,
    const DonorLeafShape* donorLeaves = nullptr,
    WarmStartReport* report = nullptr,
    const DonorRelabeling* relabeling = nullptr) {
  WarmStartResult result;
  bool altered;
  return warmVerdictMatchesInstall(sampler, donor, map, currentPredictors,
                                   result, altered, donorLeaves, report,
                                   relabeling) &&
         result == WarmStartResult::ok && altered;
}
// Flags the first ordinal rule among flat trees as sending missing values
// right; false when none splits on an ordinal column.
bool sendFirstOrdinalRuleMissingRight(std::vector<std::vector<FlatNode>>& trees);

// A burned-in sampler for mutation tests: strong signal in both columns so
// trees certainly split.
std::unique_ptr<ConstantLeafSampler> makeBurnedInSampler(
  std::vector<double>& x, std::vector<double>& y, size_t n, ext_rng* rng);
void makeMutationData(std::vector<double>& x, std::vector<double>& y,
                       size_t n);

// A mixed dense + CSC predictor view for the engine builders: the fields a
// container-shaped fixture fills, gathered in one call.
inline PredictorSource mixedPredictorSource(
    size_t numRows, size_t numColumns, const double* denseValues,
    const int* pointers, const int* rows, const double* values,
    const std::int32_t* columnSources,
    const ColumnKind* columnTypes = nullptr,
    const std::uint32_t* categoryCounts = nullptr,
    const xint_t* referenceCodes = nullptr) {
  PredictorSource source;
  source.numRows = numRows;
  source.numColumns = numColumns;
  source.denseValues = denseValues;
  source.cscColumnPointers = pointers;
  source.cscRowIndices = rows;
  source.cscValues = values;
  source.columnSources = columnSources;
  source.columnTypes = columnTypes;
  source.categoryCounts = categoryCounts;
  source.referenceCodes = referenceCodes;
  return source;
}

// A logical matrix held both densely and as CSC arrays, for comparing the
// two build paths over identical values.
struct CscFixture {
  size_t n = 0, p = 0;
  std::vector<double> dense;   // column-major, zeros where nothing stored
  std::vector<int> pointers;   // p + 1
  std::vector<int> rows;
  std::vector<double> values;
  // the all-CSC column map (column j is CSC column j, the engine's ~j): the
  // spelling a bare sparse design takes through the one predictor view
  std::vector<std::int32_t> allCscSources;

  // fraction of rows stored per column; stored NaNs count as entries, the
  // Matrix convention for missing values
  void build(size_t n_, const std::vector<double>& nonzeroFractions,
             size_t numMissingPerColumn = 0) {
    n = n_;
    p = nonzeroFractions.size();
    dense.assign(n * p, 0.0);
    pointers.assign(p + 1, 0);
    rows.clear();
    values.clear();
    for (size_t j = 0; j < p; ++j) {
      size_t numMissing = 0;
      for (size_t i = 0; i < n; ++i) {
        if (runif01() >= nonzeroFractions[j]) continue;
        double value = 0.5 + runif01();
        if (numMissing < numMissingPerColumn) {
          value = std::nan("");
          ++numMissing;
        }
        dense[i + j * n] = value;
        rows.push_back(static_cast<int>(i));
        values.push_back(value);
      }
      pointers[j + 1] = static_cast<int>(rows.size());
    }
    allCscSources.resize(p);
    for (size_t j = 0; j < p; ++j)
      allCscSources[j] = ~static_cast<std::int32_t>(j);
  }
};

/// The samplers the four factories make of one design: a constant leaf's, the
/// same over a store built beforehand, two amplitude forests' and a
/// multinomial response's.
enum class CreationRoute { ingesting, overStore, amplitude, multinomial };
constexpr CreationRoute creationRoutes[] = {
  CreationRoute::ingesting, CreationRoute::overStore, CreationRoute::amplitude,
  CreationRoute::multinomial};
const char* nameOf(CreationRoute route);

/// A design held densely and as CSC arrays, with a response for each route:
/// two sparse columns a store keeps in rank storage and two it densifies.
struct CreationFixture {
  static constexpr size_t n = 240, p = 4, numCategories = 3;
  /// The family y is a response of, which the multinomial route does not read.
  ResponseFamily family = ResponseFamily::gaussian;
  CscFixture design;
  std::vector<double> y, basis;
  std::vector<int> counts;
  std::vector<double> trials;
  CreationFixture();
  PredictorSource sparseSource() const {
    return mixedPredictorSource(n, p, nullptr, design.pointers.data(),
                                design.rows.data(), design.values.data(),
                                design.allCscSources.data());
  }
  /// The sampler of \p route, its predictors the dense block \p x or, where
  /// that is null, options.predictors; null where the factory refuses.
  std::unique_ptr<SamplerBase> create(CreationRoute route, const double* x,
                                      const SamplerOptions& options,
                                      ext_rng* const* rngs) const;
};

/// Chain c's forest f totals through the sampler's own read.
template <typename S>
std::vector<double> forestTotals(const S& sampler, std::size_t c,
                                 std::size_t f = 0) {
  std::vector<double> out(sampler.numObservations());
  sampler.forestTotalFits(c, f, out.data());
  return out;
}

// The forest cache rule's measure. A forest's cached totalFits may differ from
// its tree fits summed in tree order by accumulated ADDITIVE rounding only: the
// sweep keeps the cache by difference updates, each rounding at the scale of
// the forest's working response at that sweep, so the gap is bounded by
// C eps max_s max_i |forestY_i(s)| sqrt(sweeps). Returns forest f's worst gap
// in units of eps scaleMax sqrt(sweeps), where scaleMax is the caller's
// running maximum of max_i |forestY_i| over the sweeps it has seen, updated
// here first: the gap keeps the rounding of a sweep whose multiplier was small
// and whose response was large after the multiplier grows again. forestY is
// recovered from the last sweep's residual as treeY + totalFits - the last
// tree's fits, which is the response those updates rounded against, and is
// floored at 1 so a forest with a tiny response is still held to an absolute
// floor.
template <typename C>
double forestCacheGapRatio(const C& chain, std::size_t f, std::size_t sweeps,
                           double& scaleMax) {
  const std::vector<double>& total = TestPeer::totalFitsInForest(chain, f);
  std::size_t n = total.size(), numTrees = chain.numTreesInForest(f);
  if (numTrees == 0) return 0.0;
  std::vector<double> fits(n * numTrees);
  TestPeer::forestTreeFits(chain, f, fits.data());
  const auto& resid = TestPeer::residual(chain, f);
  const double* last = fits.data() + (numTrees - 1) * n;
  double gap = 0.0;
  scaleMax = std::max(scaleMax, 1.0);
  for (std::size_t i = 0; i < n; ++i) {
    double gather = 0.0;
    for (std::size_t t = 0; t < numTrees; ++t) gather += fits[t * n + i];
    gap = std::max(gap, std::fabs(total[i] - gather));
    if (i < resid.size())
      scaleMax =
        std::max(scaleMax, std::fabs(static_cast<double>(resid[i]) + total[i] -
                                     last[i]));
  }
  double root = std::sqrt(static_cast<double>(sweeps > 0 ? sweeps : 1));
  return gap / (std::numeric_limits<double>::epsilon() * scaleMax * root);
}

// C in that bound, shared by the drift pin (testAmplitudeCacheDrift) and the
// fuzz invariant. Measured with no multiplicative leaf transform in the
// engine: the pin's worst ratio was 5.0 (probit, the 50 + 25 tree ensemble)
// and the fuzz's 5.0 over 1000 seeds; C is ten times that. The fuzz once read
// 184, when its running scale was sampled only after each op and so missed
// the working response of all but the last sweep of a multi-sweep
// grow-from-root; its grow op now runs a sweep at a time. The removed
// rescaling move multiplied the gap and reached 4.7e10 (probit) and 7.7e11
// (logistic) at the latent gate's shape within 5000 sweeps.
constexpr double forestCacheGapBound = 50.0;

// What a program of component tests does before the first of them.
void readyTestProcess();

// ext_printf is Rprintf (external/io.h), whose real implementation needs a
// live R session and segfaults without one, so this host defines the symbol
// itself and the executable's definition binds ahead of the framework's.
// Output is discarded unless a capture is armed, which is how the engine's
// info dumps become assertable here.
void beginPrintCapture(std::string& sink);
void endPrintCapture();

// Distribution checks shared by the suites (common.cpp): probabilities from
// log weights, Pearson's statistic against a fully specified distribution of
// probabilities over counts, and its chi-square upper tail.
std::vector<double> normalizedFromLogWeights(
  const std::vector<double>& logWeights);
double chiSquareStatistic(const std::vector<double>& counts,
                          const std::vector<double>& probabilities,
                          double numDraws);
double chiSquareUpperTail(double statistic, double df);
/// The p-value of the chi-square test that draws counted in \p counts fall in
/// cells of equal probability.
double equalCellsPValue(const std::vector<double>& counts);

/// Holds what \p draw gives to be uniform on (0, 1), as a draw sent through its
/// own distribution function is, by a chi-square test over 100 cells of a
/// million draws. Seen nine times in ten: a gap of 0.005 in the distribution
/// function that is spread over the cells, or one cell's share wrong by a tenth
/// of itself. \p suite and \p what name the draw where it is reported.
template <typename Draw>
void checkUniform(const char* suite, const char* what, Draw draw) {
  const int numDraws = 1000000;
  std::vector<double> counts(100, 0.0);
  bool inside = true;
  for (int i = 0; i < numDraws; ++i) {
    const double p = draw();
    // so written that NaN is outside
    if (!(p >= 0.0 && p <= 1.0)) {
      inside = false;
      continue;
    }
    counts[std::min(static_cast<std::size_t>(100.0 * p), counts.size() - 1)] +=
      1.0;
  }
  const double p = equalCellsPValue(counts);
  printf("%s: %s, chi-square p %.3g\n", suite, what, p);
  char message[128];
  std::snprintf(message, sizeof message, "%s, %s: every draw is in its range",
                suite, what);
  check(inside, message);
  std::snprintf(message, sizeof message, "%s, %s: the draws' distribution",
                suite, what);
  check(p >= 1e-4, message);
}

/// A standard normal's chance past \p x relative to that past \p from, at most
/// x, from logs, which hold their digits where the chances do not.
double relativeUpperTail(double x, double from);

/// \brief One logistic row's log-likelihood at log-odds \p eta, written apart
/// from the engine's.
///
/// \p count times log dbinom(\p successes, \p trials, plogis(\p eta)), the log
/// choose constant from lgamma; a binary row is one trial.
inline double logisticRowLogLikelihood(double successes, double trials,
                                       double count, double eta) {
  double logChoose = std::lgamma(trials + 1.0) - std::lgamma(successes + 1.0) -
                     std::lgamma(trials - successes + 1.0);
  return count * (logChoose + successes * eta -
                  trials * (std::max(eta, 0.0) +
                            std::log1p(std::exp(-std::fabs(eta)))));
}

/// \brief PG(\p b, \p c)'s mean and variance (Polson, Scott and Windle 2013).
///
/// The mean is b tanh(c / 2) / (2 c) and the variance
/// b (sinh c - c) sech^2(c / 2) / (4 c^3): by their series
/// b / 4 (1 - c^2 / 12) and b / 24 (1 - c^2 / 5) near zero, the variance
/// elsewhere in exponentials of -|c|, where sech^2 underflows.
inline void polyaGammaMoments(double b, double c, double& mean,
                              double& variance) {
  double a = std::fabs(c), e = std::exp(-a);
  bool small = a < 1.0e-2;
  mean = small ? 0.25 * b * (1.0 - a * a / 12.0)
               : b * std::tanh(0.5 * a) / (2.0 * a);
  variance = small ? b / 24.0 * (1.0 - a * a / 5.0)
                   : b * (1.0 - e * e - 2.0 * a * e) /
                       (2.0 * a * a * a * (1.0 + e) * (1.0 + e));
}

// One entry point per translation unit, called from main() in original
// test order; each runs its area's tests, filtered by suite name there.
void runNmathTests();
void runDataTests();
void runTreeTests(ext_rng* rng);
void runScanTests();
void runGrowTests(ext_rng* rng);
// draws from its own generators
void runDartTests();
void runMovesTests(ext_rng* rng);
void runInteractionTests(ext_rng* rng);
void runModelTests(ext_rng* rng);
void runSamplerTests(ext_rng* rng);
void runShapeTests(ext_rng* rng);
// the flat C API's per-draw struct and its registration; takes no rng
void runCapiTests();
// the R-free half of the bridge: the shared refusals and the translate stage;
// own rngs
void runBridgeCoreTests();
// The observer that writes a run's draws in an R fit's order; takes no rng.
void runFitDrawsTests();
void runStateTests(ext_rng* rng);
// no rng argument on purpose: the ensemble oracle owns its generator and
// restores the shared runif01 stream, so it neither shifts nor is shifted by
// any other suite's draws
void runEnsembleTests();
// The monotone leaf-order counter; own rng, restores the runif01 stream.
void runMonotoneTests();
// Which optional functions each kind of sampler offers; own rngs, draws nothing
// from the runif01 stream.
void runCapabilitiesTests();
// The chain view's shared level move against closed forms; own rngs, draws
// nothing from the runif01 stream.
void runLevelShiftTests();
// Allocation failures in a sweep, through the binary's replaced allocation
// functions; own rngs, draws nothing from the runif01 stream.
void runAllocTests();
// its own generators; restores rngState
void runFrequencyTests();
// the end-of-sweep check; its own generators, restores rngState
void runSweepCheckTests();
// the per-row marks and the inventory of the entries that write a sampler;
// its own generators, draws nothing from rngState
void runMarksTests();
// The row passes against loops written out in the suite; restores the shared
// runif01 stream.
void runRowPassTests();
/// A tree's fits by row and what is summed from them; its own rngs, and draws
/// nothing from rngState.
void runTreeFitsTests();
void runLeafMapTests();
// The row tests and the loop that moves rows; restores the shared runif01
// stream.
void runRowTestTests();
// The bytes misc_findBytes finds against a plain loop's; its own generator.
void runByteScanTests();
// tree_rows.hpp: a tree's rows under a map and under a list
void runTreeRowsTests();
// Each kind of response's row of facts against its class and the factories;
// own rngs, draws nothing from the runif01 stream.
void runResponseFactsTests();
void runFuzzTests(int numSeeds);
// The certified Polya-Gamma evaluator against its reference tables; own rng.
void runPgdensityTests();
// The stateless Polya-Gamma draws and their bounds against reference tables;
// own rngs.
void runPgdrawTests();
// The one-row Polya-Gamma step and the bounds it decides on; own rngs.
void runPgstepTests();
// The exact gate on the rows the step's bounds free; own rngs.
void runPgfreedTests();
// The per-row draw and the loops that call it; own rngs.
void runPgrowsTests();
// The Polya-Gamma unit draw against a written-out reference; own rngs.
void runPgunitTests();
// The exponential and each draw that takes one, against exact distribution
// functions; own rngs.
void runExponentialTests();
// The standard normal and the normal past a bound: their tables, every layer
// and strip, and their distributions; own rngs.
void runNormalTests();
// The latents of a row of a large total and the Poisson draw they take, against
// reference values, their likelihood and one row's posterior; own rngs.
void runGammarowsTests();
// The sweep whose rows of large totals make its trees' draws a block, kept or
// refused: its two directions, and what a refusal and a sweep cut short leave;
// own rngs.
void runGammablockTests();
// The pgfreed suite's slow arms, run only when named: small shapes' cold
// starts, the capped K and the band below the mean draw; own rngs.
void runPgfreedSmallShapeTests();
void runPgfreedCappedTests();
void runPgfreedBandTests();

#endif  // TESTS_CPP_COMMON_HPP
