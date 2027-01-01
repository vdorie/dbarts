// Allocation failures inside a sweep. The global allocation functions are
// replaced for the whole binary: unarmed they count, armed they fail the N-th
// allocation, that one alone or, as when memory has run out, it and every
// later one. bartcore is header-only, so every engine vector allocates
// through them. Each arm builds a fresh sampler for every N - scratch
// capacity survives setState, so a reused one would no longer make the
// allocations it was counted making - installs one chain state, fails the
// N-th allocation of the step for every N that step makes, and checks that
// the chain is left whole: the totals those of the trees, a state that reads
// and installs, a next sweep that is finite and consistent, and after it the
// fits the trees route the rows to.

#include "common.hpp"

#include "bridge_core.hpp"

#include <algorithm>
#include <cstdlib>
#include <functional>
#include <initializer_list>
#include <new>

namespace {

std::atomic<bool> allocationCounting{false};
std::atomic<long> allocationCount{0};
std::atomic<bool> allocationArmed{false};
std::atomic<long> allocationCountdown{0};
/// Whether the allocations after the armed one fail too.
std::atomic<bool> allocationFailsOn{false};
/// The blocks allocated and not yet given back.
std::atomic<long> liveBlocks{0};

/// Null where the armed countdown reaches this allocation.
void* allocateOrFail(std::size_t size, std::size_t alignment) {
  if (allocationCounting.load(std::memory_order_relaxed))
    allocationCount.fetch_add(1, std::memory_order_relaxed);
  if (allocationArmed.load(std::memory_order_relaxed)) {
    long left = allocationCountdown.fetch_sub(1, std::memory_order_relaxed);
    bool failsOn = allocationFailsOn.load(std::memory_order_relaxed);
    if (left == 1 && !failsOn)
      allocationArmed.store(false, std::memory_order_relaxed);
    if (left == 1 || (left < 1 && failsOn)) return nullptr;
  }
  if (size == 0) size = 1;
  void* p = nullptr;
  if (alignment <= alignof(std::max_align_t)) p = std::malloc(size);
  else if (posix_memalign(&p, alignment, size) != 0) p = nullptr;
  if (p != nullptr) liveBlocks.fetch_add(1, std::memory_order_relaxed);
  return p;
}

void giveBack(void* p) noexcept {
  if (p != nullptr) liveBlocks.fetch_sub(1, std::memory_order_relaxed);
  std::free(p);
}

void* allocateOrThrow(std::size_t size, std::size_t alignment) {
  void* p = allocateOrFail(size, alignment);
  if (p == nullptr) throw std::bad_alloc();
  return p;
}

}  // namespace

void* operator new(std::size_t size) {
  return allocateOrThrow(size, alignof(std::max_align_t));
}
void* operator new[](std::size_t size) {
  return allocateOrThrow(size, alignof(std::max_align_t));
}
void* operator new(std::size_t size, std::align_val_t alignment) {
  return allocateOrThrow(size, static_cast<std::size_t>(alignment));
}
void* operator new[](std::size_t size, std::align_val_t alignment) {
  return allocateOrThrow(size, static_cast<std::size_t>(alignment));
}
void* operator new(std::size_t size, const std::nothrow_t&) noexcept {
  return allocateOrFail(size, alignof(std::max_align_t));
}
void* operator new[](std::size_t size, const std::nothrow_t&) noexcept {
  return allocateOrFail(size, alignof(std::max_align_t));
}
void* operator new(std::size_t size, std::align_val_t alignment,
                   const std::nothrow_t&) noexcept {
  return allocateOrFail(size, static_cast<std::size_t>(alignment));
}
void* operator new[](std::size_t size, std::align_val_t alignment,
                     const std::nothrow_t&) noexcept {
  return allocateOrFail(size, static_cast<std::size_t>(alignment));
}
void operator delete(void* p) noexcept { giveBack(p); }
void operator delete[](void* p) noexcept { giveBack(p); }
void operator delete(void* p, std::size_t) noexcept { giveBack(p); }
void operator delete[](void* p, std::size_t) noexcept { giveBack(p); }
void operator delete(void* p, std::align_val_t) noexcept { giveBack(p); }
void operator delete[](void* p, std::align_val_t) noexcept { giveBack(p); }
void operator delete(void* p, std::size_t, std::align_val_t) noexcept {
  giveBack(p);
}
void operator delete[](void* p, std::size_t, std::align_val_t) noexcept {
  giveBack(p);
}
void operator delete(void* p, const std::nothrow_t&) noexcept { giveBack(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { giveBack(p); }
void operator delete(void* p, std::align_val_t,
                     const std::nothrow_t&) noexcept { giveBack(p); }
void operator delete[](void* p, std::align_val_t,
                       const std::nothrow_t&) noexcept { giveBack(p); }

namespace {

/// The allocations \p body makes.
template <typename F>
long countAllocations(F&& body) {
  allocationCount.store(0, std::memory_order_relaxed);
  allocationCounting.store(true, std::memory_order_relaxed);
  body();
  allocationCounting.store(false, std::memory_order_relaxed);
  return allocationCount.load(std::memory_order_relaxed);
}

/// Which allocations an armed run fails: the N-th alone, or it and every
/// later one.
enum class Failing { one, everyLater };

/// Whether \p body threw an allocation failure with its N-th allocation
/// failed; reached says whether it made an N-th. Any other exception is a
/// failure of the test. Where \p message is given, it takes the failure's
/// what().
template <typename F>
bool failsAt(long n, F&& body, bool& otherException, bool& reached,
             std::string* message = nullptr, Failing failing = Failing::one) {
  allocationFailsOn.store(failing == Failing::everyLater,
                          std::memory_order_relaxed);
  allocationCountdown.store(n, std::memory_order_relaxed);
  allocationArmed.store(true, std::memory_order_relaxed);
  bool threw = false;
  try {
    body();
  } catch (const std::bad_alloc& failure) {
    threw = true;
    if (message != nullptr) *message = failure.what();
  } catch (...) {
    otherException = true;
  }
  allocationArmed.store(false, std::memory_order_relaxed);
  reached = allocationCountdown.load(std::memory_order_relaxed) <= 0;
  return threw;
}

/// Whether every column that splits by threshold holds as many points as its
/// count says, increasing, with no weights or one per interval.
bool gridIsWhole(const ColumnStore& data) {
  for (std::size_t j = 0; j < data.numPredictors; ++j) {
    if (!data.splitsByThreshold(j)) continue;
    const std::vector<double>& points = data.cutPoints[j];
    if (points.size() != data.numCuts[j]) return false;
    for (std::size_t k = 1; k < points.size(); ++k)
      if (!(points[k - 1] < points[k])) return false;
    if (!data.cutMass[j].empty() && data.cutMass[j].size() != points.size() + 1)
      return false;
  }
  return true;
}

/// Whether every column that splits by threshold holds the codes of one of
/// \p sources' columns (column-major, the store's row count each, null
/// entries skipped) quantized on the grid the store holds: a step that moves
/// the store leaves each column moved or not, never part way.
bool codesAreTheGrids(const ColumnStore& data,
                      std::initializer_list<const double*> sources) {
  std::size_t n = data.numObservations;
  auto holds = [&](std::size_t j) {
    for (const double* source : sources) {
      if (source == nullptr) continue;
      bool all = true;
      for (std::size_t i = 0; i < n && all; ++i)
        all = data.codeAt(j, i) == data.codeFor(j, source[j * n + i]);
      if (all) return true;
    }
    return false;
  };
  for (std::size_t j = 0; j < data.numPredictors; ++j)
    if (data.splitsByThreshold(j) && !holds(j)) return false;
  return true;
}

/// Whether every test column whose values the store keeps holds their codes
/// on the grid the store holds.
bool testCodesAreTheGrids(const ColumnStore& data) {
  if (data.numTestObservations == 0) return true;
  for (std::size_t j = 0; j < data.numPredictors; ++j) {
    const double* values = data.test.sources[j].residentRaw;
    for (std::size_t i = 0; values != nullptr && i < data.numTestObservations;
         ++i)
      if (data.test.codeAt(j, i) != data.codeFor(j, values[i])) return false;
  }
  return true;
}

struct HarnessTally {
  long allocations = 0, failed = 0, absorbed = 0, consistent = 0,
       described = 0, readable = 0, continued = 0, routed = 0, kept = 0;
  bool otherException = false;
  bool checksKept = false;
};

/// Whether two flattened trees split alike: the same nodes, variables,
/// directions and cut points or level masks, whatever their leaf values.
bool sameStructure(const std::vector<FlatNode>& a,
                   const std::vector<FlatNode>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i].variable != b[i].variable ||
        a[i].numMaskWords != b[i].numMaskWords || a[i].flags != b[i].flags)
      return false;
    if (a[i].variable != invalidVariable && a[i].mask != b[i].mask)
      return false;
  }
  return true;
}

/// Whether every tree of \p state splits as the same tree does in one of
/// \p sweeps, the states an unfailed step passes through at each sweep's
/// end: a move that throws puts its tree back as it was before the
/// proposal, so a failed sweep leaves each tree as the sweep before it or
/// the sweep it was in left it.
bool everyTreeIsOneSwept(const SamplerStateData& state,
                         const std::vector<SamplerStateData>& sweeps) {
  for (std::size_t c = 0; c < state.chains.size(); ++c)
    for (std::size_t f = 0; f < state.chains[c].forests.size(); ++f) {
      const auto& trees = state.chains[c].forests[f].trees;
      for (std::size_t t = 0; t < trees.size(); ++t) {
        bool found = false;
        for (const SamplerStateData& sweep : sweeps)
          found = found ||
            sameStructure(trees[t], sweep.chains[c].forests[f].trees[t]);
        if (!found) return false;
      }
    }
  return true;
}

/// Every chain's every forest's per-tree fits, and the variance surface,
/// against those of a new sampler \p make builds and hands \p sampler's
/// state: that one routes the rows through each tree's structure and its leaf
/// values as the state holds them, so a leaf map, table or fit left behind its
/// tree shows here, where the totals, re-summed from the map, agree with it.
template <typename S, typename Make>
bool fitsAreTheTreesRouted(S& sampler, Make&& make) {
  SamplerStateData state;
  sampler.getState(state);
  auto fresh = make();
  if (!fresh->setState(state, nullptr)) return false;
  auto near = [](double a, double b) {
    return std::fabs(a - b) <= 1e-9 * (1.0 + std::fabs(b));
  };
  std::size_t n = sampler.data().numObservations;
  for (std::size_t c = 0; c < sampler.numChains(); ++c) {
    for (std::size_t f = 0; f < sampler.numForests(); ++f) {
      std::size_t numTrees = sampler.chain(c).numTreesInForest(f);
      std::vector<double> live(n * numTrees), routed(n * numTrees);
      TestPeer::forestTreeFits(sampler.chain(c), f, live.data());
      TestPeer::forestTreeFits(fresh->chain(c), f, routed.data());
      for (std::size_t i = 0; i < live.size(); ++i)
        if (!near(live[i], routed[i])) return false;
    }
    if (sampler.chain(c).hasVarianceForest()) {
      const auto& live = TestPeer::varianceForest(sampler.chain(c));
      const auto& routed = TestPeer::varianceForest(fresh->chain(c));
      for (std::size_t i = 0; i < n; ++i)
        if (!near(live.combinedVariance[i], routed.combinedVariance[i]))
          return false;
    }
  }
  return true;
}

/// Where a step leaves the rows its checks route: in the store a new
/// sampler holds, or, for a step that moves the store, in the failed
/// chain's own store alone, a state read from it then installed on a new
/// sampler over the predictors it was built on, since its grid may be
/// another.
enum class RowsIn { newSampler, ownStore };

/// For every allocation \p step makes from \p start on a sampler \p make
/// builds, a run of it with that allocation failed. Each run is on a new
/// sampler, since a sampler keeps the room a step grew: a second step from
/// the same state allocates less than the first.
///
/// \p sweeps, where given, holds the states an unfailed step passes
/// through at each sweep's end, and each failure must leave every tree as
/// one of them has it (everyTreeIsOneSwept). Where \p predictors is given,
/// each column's codes must be those of it or of \p moved, the predictors
/// the step installs, on the store's grid (codesAreTheGrids).
///
/// Every test row the sampler holds is routed before the step, so that no tree
/// is marked to route them again but by the step or its settle: a tree either
/// changed and did not mark sends a test row where its map does not say.
template <typename Make, typename Step>
HarnessTally failEachAllocation(Make&& make, const SamplerStateData& start,
                                Step&& step,
                                RowsIn rowsIn = RowsIn::newSampler,
                                const double* predictors = nullptr,
                                const std::vector<SamplerStateData>* sweeps =
                                  nullptr,
                                const double* moved = nullptr) {
  // the fits the trees route the rows to, through each chain's own store
  // and, where it has not moved, through a new sampler given its state
  auto routed = [&](auto& sampler) {
    for (std::size_t c = 0; c < sampler.numChains(); ++c)
      if (!TestPeer::treesRouteTheirRows(sampler.chain(c)) ||
          !TestPeer::testLeavesHold(sampler.chain(c)))
        return false;
    return rowsIn != RowsIn::newSampler || fitsAreTheTreesRouted(sampler, make);
  };
  auto described = [&](auto& sampler) {
    if (!gridIsWhole(sampler.data()) || !testCodesAreTheGrids(sampler.data()))
      return false;
    if (predictors != nullptr &&
        !codesAreTheGrids(sampler.data(), {predictors, moved}))
      return false;
    for (std::size_t c = 0; c < sampler.numChains(); ++c)
      if (!TestPeer::leafTablesCoverTrees(sampler.chain(c)) ||
          !TestPeer::monotoneLeavesInOrder(sampler.chain(c)) ||
          !TestPeer::everyLeafHoldsARow(sampler.chain(c)) ||
          !TestPeer::leafCovariatesAreStandardized(sampler.chain(c)) ||
          !TestPeer::testStorageCoversTheStore(sampler.chain(c)))
        return false;
    return routed(sampler);
  };
  auto begin = [&](auto& sampler) {
    bool installed = sampler.setState(start, nullptr);
    for (std::size_t c = 0; c < sampler.numChains(); ++c)
      TestPeer::routeTestLeaves(sampler.chain(c));
    return installed;
  };
  HarnessTally tally;
  tally.checksKept = sweeps != nullptr;
  Results none;
  {
    auto sampler = make();
    check(begin(*sampler), "allocation harness: the start state installs");
    tally.allocations = countAllocations([&]() { step(*sampler); });
  }
  for (long n = 1; n <= tally.allocations; ++n) {
    auto sampler = make();
    begin(*sampler);
    bool reached = false;
    if (!failsAt(n, [&]() { step(*sampler); }, tally.otherException,
                 reached)) {
      if (reached) ++tally.absorbed;
      continue;
    }
    ++tally.failed;
    if (totalsAreTheTrees(*sampler, 1e-12)) ++tally.consistent;
    // the state read before any further sweep is each chain: its tables
    // cover its trees, its monotone leaves are in order, every leaf holds a
    // row, and its fits are those its trees route the rows to
    if (described(*sampler)) ++tally.described;
    // the state installs on a new sampler, so the failed one runs on from
    // what the failure left, not from maps an install rebuilds
    SamplerStateData after;
    sampler->getState(after);
    if (sweeps != nullptr && everyTreeIsOneSwept(after, *sweeps)) ++tally.kept;
    if (make()->setState(after, predictors)) ++tally.readable;
    sampler->run(0, 1, none);
    if (totalsAreTheTrees(*sampler, 1e-9)) ++tally.continued;
    if (routed(*sampler)) ++tally.routed;
  }
  return tally;
}

/// What the store holds and a state leaves out: the columns that can hold a
/// missing value, every training and test row's codes and the values a leaf
/// reads.
std::vector<double> storeValues(const ColumnStore& data) {
  std::vector<double> values(data.hasMissing.begin(), data.hasMissing.end());
  for (std::size_t j = 0; j < data.numPredictors; ++j) {
    for (std::size_t i = 0; i < data.numObservations; ++i)
      values.push_back(static_cast<double>(data.codeAt(j, i)));
    for (std::size_t i = 0; i < data.numTestObservations; ++i)
      values.push_back(static_cast<double>(data.test.codeAt(j, i)));
  }
  for (double value : data.gatheredRawValues)
    values.push_back(isNA(value) ? -HUGE_VAL : value);
  return values;
}

/// A sampler written down: its store, the whole state getState reads, and
/// that state again one sweep on, so its next draws too.
struct Twin {
  std::vector<double> store;
  SamplerStateData state, next;
  template <typename S>
  explicit Twin(S& sampler) : store(storeValues(sampler.data())) {
    sampler.getState(state);
    Results none;
    sampler.run(0, 1, none);
    sampler.getState(next);
  }
};

/// Whether \p sampler is bit for bit \p twin, its next draws included.
template <typename S>
bool isTheTwin(S& sampler, const Twin& twin) {
  Twin mine(sampler);
  return mine.store == twin.store && statesIdentical(mine.state, twin.state) &&
         statesIdentical(mine.next, twin.next);
}

/// A step that leaves the sampler as it was whenever it fails: the sampler
/// \p started builds, failed at each of \p step's allocations in turn, is
/// its twin (isTheTwin), one built the same way and never given the step.
template <typename Started, typename Step>
void checkFailuresLeaveTheTwin(Started&& started, Step&& step,
                               const std::string& name,
                               Failing failing = Failing::one) {
  const Twin twin(*started());
  auto counted = started();
  long allocations = countAllocations([&]() { step(*counted); });
  long failed = 0, twins = 0;
  bool otherException = false;
  for (long n = 1; n <= allocations; ++n) {
    auto sampler = started();
    bool reached = false;
    if (!failsAt(n, [&]() { step(*sampler); }, otherException, reached,
                 nullptr, failing))
      continue;
    ++failed;
    if (isTheTwin(*sampler, twin)) ++twins;
  }
  check(failed > 0 && !otherException,
        (name + ": allocation failures reach the caller").c_str());
  check(twins == failed,
        (name + ": after each failure the sampler is bit for bit one never "
                "given the call, and its next sweep draws the same")
          .c_str());
  printf("ok: %s, the sampler as it was (%ld failures)\n", name.c_str(),
         failed);
}

/// The same from the sampler \p make builds and given \p start. The twin is
/// given it too, since a restore installs each chain's state from its
/// flattened trees, as setState does.
template <typename Make, typename Step>
void checkFailuresLeaveTheTwin(Make&& make, const SamplerStateData& start,
                               Step&& step, const std::string& name) {
  checkFailuresLeaveTheTwin(
    [&]() {
      auto sampler = make();
      sampler->setState(start, nullptr);
      return sampler;
    },
    step, name);
}

/// What a step that failed part way is owed. A call that completes keeps the
/// draws held before it whole until it is done, and made again leaves the
/// sampler one that never failed does. A run goes on from the draws it had
/// made, and is owed neither.
enum class MadeAgain { completes, goesOn };

/// A step that may stop part way: after each failure, here with every later
/// allocation failed too, the sampler still reads a state a new one takes,
/// as a copy does, and the step made again on it does as \p again says.
template <typename Make, typename Step>
void checkFailuresLeaveACopy(Make&& make, const SamplerStateData& start,
                             Step&& step, const std::string& name,
                             MadeAgain again) {
  auto started = [&]() {
    auto sampler = make();
    sampler->setState(start, nullptr);
    return sampler;
  };
  auto done = started();
  SamplerStateData held;
  done->getState(held);
  long allocations = countAllocations([&]() { step(*done); });
  const Twin twin(*done);
  long failed = 0, copied = 0, kept = 0, completed = 0;
  bool otherException = false;
  for (long n = 1; n <= allocations; ++n) {
    auto sampler = started();
    bool reached = false;
    if (!failsAt(n, [&]() { step(*sampler); }, otherException, reached,
                 nullptr, Failing::everyLater))
      continue;
    ++failed;
    SamplerStateData left;
    sampler->getState(left);
    if (make()->setState(left, nullptr)) ++copied;
    if (again == MadeAgain::goesOn || keptDrawsIdentical(left, held)) ++kept;
    step(*sampler);
    if (again == MadeAgain::goesOn || isTheTwin(*sampler, twin))
      ++completed;
  }
  check(failed > 0 && !otherException,
        (name + ": allocation failures reach the caller").c_str());
  check(copied == failed,
        (name + ": after each failure a new sampler takes the state it reads")
          .c_str());
  check(kept == failed,
        (name + ": after each failure the kept draws are the ones held before")
          .c_str());
  check(completed == failed,
        (name + ": made again after each failure, the call completes")
          .c_str());
  printf("ok: %s, copied and made again (%ld failures)\n", name.c_str(),
         failed);
}

/// The warm start's restore after a rebuild that fails once checks have
/// passed: the install fault (TestInstallFault) armed at each forest install
/// in turn, until the warm start makes fewer installs than the count, refuses
/// as rebuildFailed and leaves the sampler its twin, as
/// checkFailuresLeaveTheTwin has it. Over two chains the later counts fail
/// one chain with another already installed.
template <typename Make, typename Install>
void checkInstallFaultsLeaveTheTwin(Make&& make, const SamplerStateData& start,
                                    Install&& install,
                                    const std::string& name) {
  long fired = 0, refused = 0, twins = 0;
  auto untouched = make();
  untouched->setState(start, nullptr);
  const Twin twin(*untouched);
  for (long n = 1; n <= 64; ++n) {
    auto sampler = make();
    sampler->setState(start, nullptr);
    testInstallFault.countdown.store(n, std::memory_order_relaxed);
    WarmStartResult result = install(*sampler);
    if (testInstallFault.countdown.exchange(0, std::memory_order_relaxed) != 0)
      break;
    ++fired;
    refused += result == WarmStartResult::rebuildFailed;
    if (isTheTwin(*sampler, twin)) ++twins;
  }
  check(fired >= 2 && refused == fired,
        (name + ": a rebuild failed at each forest install refuses the warm "
                "start")
          .c_str());
  check(twins == fired,
        (name + ": after each failed rebuild the sampler is bit for bit one "
                "never given the call, and its next sweep draws the same")
          .c_str());
  printf("ok: %s, a failed rebuild at each of %ld installs\n", name.c_str(),
         fired);
}

void report(const HarnessTally& tally, const std::string& name) {
  // a step from a grown state may allocate nothing, as the linear leaf's
  // prior draw does, and then has no failure to test
  check(tally.allocations == 0 || tally.failed > 0,
        (name + ": a failure reaches the caller").c_str());
  check(!tally.otherException,
        (name + ": every failure leaves as an allocation failure").c_str());
  check(tally.consistent == tally.failed,
        (name + ": after each failure the totals are the trees'").c_str());
  check(tally.described == tally.failed,
        (name + ": after each failure the state it reads describes it, the "
                "store's grid whole and its codes, the test rows' too, its "
                "values', its leaf tables "
                "covering its trees, its leaf covariates standardized, its "
                "test storage covering the store's test rows, its "
                "monotone leaves in order, "
                "every leaf holding a row, its fits those its trees route "
                "the rows to and its test rows' leaves those its unmarked "
                "trees send them to").c_str());
  check(!tally.checksKept || tally.kept == tally.failed,
        (name + ": after each failure every tree is as a sweep's end left "
                "it, the proposal in flight taken back").c_str());
  check(tally.readable == tally.failed,
        (name + ": after each failure the state reads and installs").c_str());
  check(tally.continued == tally.failed,
        (name + ": after each failure the next sweep is finite and "
                "consistent").c_str());
  check(tally.routed == tally.failed,
        (name + ": after each failure and a sweep the fits are those the "
                "trees route the rows to, and so are the unmarked trees' test "
                "rows").c_str());
  printf("ok: %s (%ld allocations, %ld failures reached the caller, %ld "
         "absorbed)\n", name.c_str(), tally.allocations, tally.failed,
         tally.absorbed);
}

/// Whether \p setUp, handed a generator's seed, makes the start an arm needs
/// at \p seed or at one of the 99 seeds after it, the first that does taken.
/// \p setUp says whether its start will do. Whether trees that were drawn are
/// of the kind an arm is about is a matter of chance, so one seed would do
/// only until the draws move.
template <typename SetUp>
bool someSeedServes(std::uint32_t seed, SetUp&& setUp) {
  for (std::uint32_t k = 0; k < 100; ++k)
    if (setUp(seed + k)) return true;
  return false;
}

struct HarnessData {
  static constexpr std::size_t n = 80, p = 2, numTest = 45;
  /// xTest is empty for a sampler with no test rows.
  std::vector<double> x, y, yBinary, xTest;
  HarnessData() : x(n * p), y(n), yBinary(n) {
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = static_cast<double>((i * 37) % n) / static_cast<double>(n);
      x[n + i] = static_cast<double>((i * 11) % n) / static_cast<double>(n);
      y[i] = 2.0 * x[i] + std::sin(6.0 * x[n + i]) +
             0.1 * std::cos(static_cast<double>(i));
      yBinary[i] = y[i] > 1.0 ? 1.0 : 0.0;
    }
  }
  /// The same rows with a value in eight of column 1 missing, the column no
  /// leaf takes as a covariate, and test rows, some missing it too.
  static HarnessData withMissingAndTestRows() {
    HarnessData data;
    const double missing = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t i = 3; i < n; i += 8) data.x[n + i] = missing;
    data.xTest.resize(numTest * p);
    for (std::size_t i = 0; i < numTest; ++i) {
      data.xTest[i] = static_cast<double>((i * 17) % numTest) / numTest;
      data.xTest[numTest + i] = i % 6 == 1 ? missing
        : static_cast<double>((i * 7) % numTest) / numTest;
    }
    return data;
  }
};

/// The steps that move the store under the trees: grids of 7 and 5 cuts on
/// columns 0 and 1 (setCutPoints); column 0 shifted, so rows cross a cut,
/// for setPredictor and the per-row update; column 0 reversed, with a new
/// response, for the data replacement; and every column squeezed, for an
/// install that repairs.
struct MovedData {
  std::vector<double> cuts0, cuts1, y, x, column, replaced, squeezed;
  /// The replacement with column 1 zero in seven rows of eight, that column's
  /// other cells, and where they stand, as a CSC column.
  std::vector<double> mostlyZero, stored;
  std::vector<int> storedRows;
  int storedPointers[2] = {0, 0};
  const double* cutColumns[2];
  std::uint32_t numCuts[2];
  std::size_t columns[2] = {0, 1};
  explicit MovedData(const HarnessData& data)
    : y(data.y), x(data.x), column(HarnessData::n), replaced(data.x),
      squeezed(data.x) {
    for (int k = 1; k < 8; ++k) cuts0.push_back(k / 8.0 + 0.003);
    for (int k = 1; k < 6; ++k) cuts1.push_back(k / 6.0 + 0.002);
    cutColumns[0] = cuts0.data();
    cutColumns[1] = cuts1.data();
    numCuts[0] = static_cast<std::uint32_t>(cuts0.size());
    numCuts[1] = static_cast<std::uint32_t>(cuts1.size());
    // the column's values are 1/80 apart, its cuts between them, so a shift
    // of 0.009 takes a row past one
    for (std::size_t i = 0; i < HarnessData::n; ++i) {
      y[i] += 0.3 * std::cos(static_cast<double>(3 * i));
      x[i] += 0.009 * (static_cast<double>(i % 3) - 1.0);
      column[i] = x[i];
      // a replacement reverses the column, which a grid derived again
      // cannot absorb
      replaced[i] = 1.0 - data.x[i];
    }
    // and columns squeezed into their middle tenth empty the leaves past it
    for (std::size_t k = 0; k < HarnessData::n * HarnessData::p; ++k)
      squeezed[k] = 0.45 + 0.1 * data.x[k];
    mostlyZero = replaced;
    for (std::size_t i = 0; i < HarnessData::n; ++i) {
      double& value = mostlyZero[HarnessData::n + i];
      if (i % 8 != 0) {
        value = 0.0;
        continue;
      }
      value += 0.5;
      stored.push_back(value);
      storedRows.push_back(static_cast<int>(i));
    }
    storedPointers[1] = static_cast<int>(stored.size());
  }
  /// A sampler of \p make's with its columns squeezed under their grids,
  /// which a state grown on their own values cannot stand in unrepaired.
  template <typename Make>
  auto makeSqueezed(Make& make) const {
    auto sampler = make();
    (void) sampler->setPredictor(squeezed.data(), true, false);
    return sampler;
  }
  /// Whether \p state goes into a squeezed sampler only repaired.
  template <typename Make>
  bool installRepairs(Make& make, const SamplerStateData& state) const {
    auto sampler = makeSqueezed(make);
    bool altered = false;
    return sampler->setState(state, squeezed.data(), &altered) &&
           altered;
  }
  template <typename S>
  void setCutPoints(S& s, const HarnessData& data) const {
    s.setCutPoints(cutColumns, numCuts, columns, 2, data.x.data());
  }
  template <typename S>
  void setData(S& s) const {
    (void) s.setData(replaced.data(), y.data(), HarnessData::n, nullptr,
                     nullptr, nullptr, 0);
  }
  /// The data replacement with its rows as test rows too.
  template <typename S>
  void setDataWithTest(S& s) const {
    (void) s.setData(replaced.data(), y.data(), HarnessData::n, nullptr,
                     nullptr, replaced.data(), HarnessData::n);
  }
  /// The data replacement and its test rows with column 1 held sparse.
  template <typename S>
  void setSparseData(S& s) const {
    static constexpr std::int32_t sources[HarnessData::p] = {0, ~0};
    PredictorSource source = densePredictorSource(
      mostlyZero.data(), HarnessData::n, HarnessData::p);
    source.cscColumnPointers = storedPointers;
    source.cscRowIndices = storedRows.data();
    source.cscValues = stored.data();
    source.columnSources = sources;
    (void) s.setData(source, y.data(), nullptr, nullptr, source, nullptr, {});
  }
};

template <typename L>
std::unique_ptr<Sampler<L>> makeHarnessSampler(
  const HarnessData& data, SamplerOptions options, ext_rng** rng,
  ResponseFamily family = ResponseFamily::gaussian,
  std::size_t numTrees = 4) {
  options.numTrees = numTrees;
  const double* y =
    family == ResponseFamily::gaussian ? data.y.data() : data.yBinary.data();
  auto sampler = std::make_unique<Sampler<L>>(
    data.x.data(), y, HarnessData::n, HarnessData::p, nullptr, nullptr,
    family, 1.0, 3.0, 0.37804942330213542, options, rng);
  if (!data.xTest.empty())
    sampler->setTestPredictors(data.xTest.data(), HarnessData::numTest);
  return sampler;
}

/// Two sweeps, each recording the fits at the test rows, on as many threads
/// as the sampler has: the test rows of every tree the first changed are
/// routed again in it and in the second.
template <typename S>
void sweepTestRows(S& s) {
  double fits[2 * HarnessData::numTest * 3];
  double variances[2 * HarnessData::numTest];
  Results results;
  results.numReportedLocations = s.chain(0).numReportedLocations();
  results.testFits = fits;
  if (s.chain(0).hasVarianceForest()) results.varianceTestFits = variances;
  s.run(0, 2, results);
}

/// Births and deaths alone, half each: a birth probability of 1 would leave
/// a birth no reverse move and reject it.
SamplerOptions birthsAndDeaths(SamplerOptions options) {
  options.birthOrDeathProbability = 1.0;
  options.birthProbability = 0.5;
  options.changeProbability = 0.0;
  options.swapProbability = 0.0;
  return options;
}

/// Births and deaths only, from stumps, so the failures land around trees
/// that grow; then the prior draw of every leaf.
template <typename L>
void runLeafArms(const HarnessData& data, SamplerOptions options,
                 const std::string& leaf, std::uint32_t seed) {
  SamplerOptions everyMove = options;
  options = birthsAndDeaths(options);
  std::vector<ext_rng*> rngs;
  auto makeFrom = [&](std::uint32_t from) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, from);
    rngs.push_back(rng);
    return makeHarnessSampler<L>(data, options, &rngs.back());
  };
  auto make = [&]() { return makeFrom(seed); };
  auto sampler = make();
  SamplerStateData stumps;
  sampler->getState(stumps);
  report(failEachAllocation(make, stumps,
                            [](Sampler<L>& s) {
                              Results none;
                              s.run(0, 2, none);
                            }),
         "allocation failure in a sweep, " + leaf + " leaf, births");
  if (!data.xTest.empty())
    report(failEachAllocation(make, stumps, sweepTestRows<Sampler<L>>),
           "allocation failure in a sweep that fits test rows, " + leaf +
             " leaf");

  Results none;
  sampler->run(5, 0, none);
  SamplerStateData grown;
  sampler->getState(grown);
  report(failEachAllocation(make, grown,
                            [](Sampler<L>& s) {
                              s.sampleNodeParametersFromPrior();
                            }),
         "allocation failure in a prior leaf draw, " + leaf + " leaf");
  report(failEachAllocation(make, grown,
                            [](Sampler<L>& s) { s.sampleTreesFromPrior(); }),
         "allocation failure in a prior tree draw, " + leaf + " leaf");
  // DART's joint prior draw of the weights and every tree, at budgets of 1000
  // and of one (where a refused draw leaves every tree a bare root)
  SamplerOptions dartOptions = options;
  dartOptions.useDart = true;
  auto makeDart = [&]() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed);
    rngs.push_back(rng);
    return makeHarnessSampler<L>(data, dartOptions, &rngs.back());
  };
  SamplerStateData dartGrown;
  {
    auto dart = makeDart();
    dart->run(5, 0, none);
    dart->getState(dartGrown);
  }
  for (std::size_t budget : {std::size_t(1000), std::size_t(1)})
    report(failEachAllocation(makeDart, dartGrown,
                              [&](Sampler<L>& s) {
                                (void) s.sampleHyperparametersFromPrior(budget);
                              }),
           "allocation failure in a DART joint prior draw, " + leaf +
             " leaf, budget " + std::to_string(budget));
  // over enough trees that the first joint draw is refused part way through
  // the forest, so a failure early in the second finds the refused tree out
  // of flight, where only the refusal's own reset has made it a chain state
  auto makeManyTreesFrom = [&](std::uint32_t from) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, from);
    rngs.push_back(rng);
    return makeHarnessSampler<L>(data, dartOptions, &rngs.back(),
                                 ResponseFamily::gaussian, 100);
  };
  SamplerStateData manyGrown;
  bool once = true;
  check(someSeedServes(seed, [&](std::uint32_t from) {
          auto many = makeManyTreesFrom(from);
          many->run(5, 0, none);
          many->getState(manyGrown);
          const PriorHyperparameterDraw drawn =
            many->sampleHyperparametersFromPrior(1);
          once = once && drawn.forestAttempts == 1;
          return !drawn.forestsDrawn;
        }),
        ("DART joint prior draw, " + leaf +
         " leaf: many trees refuse the first draw").c_str());
  check(once, ("DART joint prior draw, " + leaf +
               " leaf: a budget of one makes one draw").c_str());
  // manyGrown brings its generator, so the seed built from is no matter
  report(failEachAllocation([&]() { return makeManyTreesFrom(seed); },
                            manyGrown,
                            [](Sampler<L>& s) {
                              (void) s.sampleHyperparametersFromPrior(2);
                            }),
         "allocation failure in a DART joint prior draw after a refused one, " +
           leaf + " leaf");
  report(failEachAllocation(make, stumps,
                            [&](Sampler<L>& s) { s.setState(grown, nullptr); }),
         "allocation failure in a state install, " + leaf + " leaf");
  const std::vector<std::pair<std::size_t, int>> live = {{0, -1}};
  auto warmStart = [&](Sampler<L>& s) {
    (void) s.installForests(grown, live, data.x.data());
  };
  report(failEachAllocation(make, stumps, warmStart),
         "allocation failure in a warm start, " + leaf + " leaf");
  checkFailuresLeaveTheTwin(make, stumps, warmStart,
                            "allocation failure in a warm start, " + leaf +
                              " leaf");
  if constexpr (!VectorLeafModel<L>)
    report(failEachAllocation(make, grown,
                              [](Sampler<L>& s) { s.growFromRoot(1); }),
           "allocation failure in a grow from the root, " + leaf + " leaf");

  // every move the sampler makes by default, from the grown trees, so the
  // failures land in change and swap proposals too
  auto makeEveryMove = [&]() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed);
    rngs.push_back(rng);
    return makeHarnessSampler<L>(data, everyMove, &rngs.back());
  };
  report(failEachAllocation(makeEveryMove, grown,
                            [](Sampler<L>& s) {
                              Results none;
                              s.run(0, 2, none);
                            }),
         "allocation failure in a sweep, " + leaf + " leaf, every move");

  // one move kind at a time, of those the leaf allows, three sweeps from
  // deeper trees, so swaps find a split below a split, each tree checked
  // against the trees the unfailed sweeps start and end with
  SamplerStateData deep;
  {
    auto deeper = makeEveryMove();
    deeper->setState(grown, nullptr);
    deeper->run(20, 0, none);
    deeper->getState(deep);
  }
  struct MoveKind {
    const char* name;
    double birthOrDeath, swap, perturb, ruleGibbs, change;
  };
  const MoveKind kinds[] = {{"births and deaths", 1, 0, 0, 0, 0},
                            {"changes", 0, 0, 0, 0, 1},
                            {"swaps", 0, 1, 0, 0, 0},
                            {"perturbs", 0, 0, 1, 0, 0},
                            {"rule Gibbs steps", 0, 0, 0, 1, 0}};
  for (const MoveKind& kind : kinds) {
    MoveSettings settings;
    settings.birthOrDeathProbability = kind.birthOrDeath;
    settings.swapProbability = kind.swap;
    settings.perturbProbability = kind.perturb;
    settings.ruleGibbsProbability = kind.ruleGibbs;
    settings.changeProbability = kind.change;
    if (bartcore_bridge::proposalMixIsRefused(sampler->leafModel(), settings))
      continue;
    SamplerOptions only = everyMove;
    only.birthOrDeathProbability = kind.birthOrDeath;
    only.swapProbability = kind.swap;
    only.perturbProbability = kind.perturb;
    only.ruleGibbsProbability = kind.ruleGibbs;
    only.changeProbability = kind.change;
    auto makeOnly = [&]() {
      ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, seed);
      rngs.push_back(rng);
      return makeHarnessSampler<L>(data, only, &rngs.back());
    };
    std::vector<SamplerStateData> sweeps(4);
    {
      auto unfailed = makeOnly();
      unfailed->setState(deep, nullptr);
      unfailed->getState(sweeps[0]);
      for (std::size_t k = 1; k < sweeps.size(); ++k) {
        Results none;
        unfailed->run(0, 1, none);
        unfailed->getState(sweeps[k]);
      }
    }
    report(failEachAllocation(makeOnly, deep,
                              [](Sampler<L>& s) {
                                Results none;
                                for (int k = 0; k < 3; ++k) s.run(0, 1, none);
                              },
                              RowsIn::newSampler, nullptr, &sweeps),
           "allocation failure in a move, " + leaf + " leaf, " + kind.name);
  }

  MovedData moved(data);
  report(failEachAllocation(
           make, grown, [&](Sampler<L>& s) { moved.setCutPoints(s, data); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a forced tree refresh, " + leaf + " leaf");
  report(failEachAllocation(
           make, grown, [&](Sampler<L>& s) { moved.setData(s); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.replaced.data()),
         "allocation failure in a data replacement, " + leaf + " leaf");
  report(failEachAllocation(
           make, grown, [&](Sampler<L>& s) { moved.setDataWithTest(s); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.replaced.data()),
         "allocation failure in a data replacement with test rows, " + leaf +
           " leaf");
  report(failEachAllocation(
           make, grown, [&](Sampler<L>& s) { moved.setSparseData(s); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.mostlyZero.data()),
         "allocation failure in a sparse data replacement, " + leaf + " leaf");
  report(failEachAllocation(make, grown,
                            [&](Sampler<L>& s) {
                              s.setTestPredictors(moved.replaced.data(),
                                                  HarnessData::n);
                            }),
         "allocation failure in a test data replacement, " + leaf + " leaf");
  report(failEachAllocation(
           make, grown,
           [&](Sampler<L>& s) { s.setPredictor(moved.x.data(), false, false); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a setPredictor, " + leaf + " leaf");
  report(failEachAllocation(
           make, grown,
           [&](Sampler<L>& s) { s.setPredictor(moved.x.data(), true, true); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a forced setPredictor with new grids, " + leaf +
           " leaf");
  auto squeezedMake = [&]() { return moved.makeSqueezed(make); };
  SamplerStateData repaired;
  check(someSeedServes(seed, [&](std::uint32_t from) {
          auto s = makeFrom(from);
          s->run(5, 0, none);
          s->getState(repaired);
          return moved.installRepairs(make, repaired);
        }),
        ("allocation failure in a repairing state install, " + leaf +
         " leaf: the install repairs a tree").c_str());
  report(failEachAllocation(
           squeezedMake, stumps,
           [&](Sampler<L>& s) { s.setState(repaired, moved.squeezed.data()); },
           RowsIn::ownStore, moved.squeezed.data()),
         "allocation failure in a repairing state install, " + leaf + " leaf");
  if constexpr (VectorLeafModel<L>)
    // over the squeezed values, so the constants move from the ones the
    // leaf keeps
    report(failEachAllocation(
             squeezedMake, grown,
             [](Sampler<L>& s) { (void) s.rederiveStandardization(); },
             RowsIn::ownStore, moved.squeezed.data()),
           "allocation failure in a standardization rederive, " + leaf +
             " leaf");
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// A sweep of a forest over rows of large totals (GammaRowSet) is one block: an
/// allocation that fails in it leaves every tree of the forest as the block
/// found it, not only the one whose move or draw failed. \p build(rng) makes a
/// sampler.
template <typename Build>
void runGammaBlockArm(Build&& build, const std::string& kind,
                      std::uint32_t seed) {
  std::vector<ext_rng*> rngs;
  auto make = [&]() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed);
    rngs.push_back(rng);
    auto sampler = build(&rngs.back());
    sampler->setGammaRowTestSettings({.leastTotal = 1.0});
    return sampler;
  };
  auto sweep = [](auto& s) {
    Results none;
    s.run(1, 0, none);
  };
  std::vector<SamplerStateData> start(1);
  {
    auto sampler = make();
    Results none;
    sampler->run(5, 0, none);
    sampler->getState(start[0]);
  }
  const std::string name =
    "allocation failure in a block of gamma rows, " + kind;
  const HarnessTally tally = failEachAllocation(make, start[0], sweep);
  report(tally, name);
  // a block that was decided is over, whatever failed after it
  const std::size_t numForests = start[0].chains[0].forests.size();
  std::size_t numCut = 0, numPutBack = 0;
  for (long at = 1; at <= tally.allocations; ++at) {
    auto sampler = make();
    sampler->setState(start[0], nullptr);
    bool otherException = false, reached = false;
    failsAt(at, [&]() { sweep(*sampler); }, otherException, reached);
    const std::size_t numDecided = sampler->gammaBlockCounts(0).blocks;
    if (numDecided >= numForests) continue;
    ++numCut;
    SamplerStateData after;
    sampler->getState(after);
    std::vector<SamplerStateData> before(start);
    for (SamplerStateData* state : {&after, &before[0]}) {
      auto& forests = state->chains[0].forests;
      forests.erase(forests.begin(),
                    forests.begin() + static_cast<std::ptrdiff_t>(numDecided));
    }
    if (everyTreeIsOneSwept(after, before)) ++numPutBack;
  }
  check(numCut > 3 && numPutBack == numCut,
        (name + ": a failure ahead of a forest's decision leaves its trees as "
                "the block found them").c_str());
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// runGammaBlockArm over one forest of negative binomial counts.
template <typename L>
void runOneForestBlockArm(const HarnessData& data, SamplerOptions options,
                          const std::string& leaf, std::uint32_t seed) {
  options.shape = 5.0;
  runGammaBlockArm(
    [&](ext_rng** rng) {
      return makeHarnessSampler<L>(data, options, rng, ResponseFamily::nbinom,
                                   12);
    },
    leaf + " leaf", seed);
}

/// runGammaBlockArm over the forests of a sum of them, each times amplitudes
/// that are drawn, and of a multinomial.
void runForestsBlockArms(const HarnessData& data) {
  using S = Sampler<ConstantGaussianLeaf>;
  constexpr std::size_t n = HarnessData::n, p = HarnessData::p, K = 3;
  AmplitudeSpec spec;
  spec.family = ResponseFamily::logistic;
  spec.mu.numTrees = spec.tau.numTrees = 6;
  spec.z = data.yBinary.data();
  std::vector<int> counts(n * K, 0);
  std::vector<double> successes(n), trials(n, 9.0);
  for (std::size_t i = 0; i < n; ++i) {
    successes[i] = static_cast<double>(i % 9);
    for (std::size_t j = 0; j < 9; ++j) ++counts[(i + j * j) % K * n + i];
  }
  SamplerOptions options;
  runGammaBlockArm(
    [&](ext_rng** rng) {
      SamplerOptions grouped;
      grouped.trials = trials.data();
      return std::make_unique<S>(data.x.data(), successes.data(), n, p, nullptr,
                                 nullptr, 1.0, 3.0, 1.0, grouped, spec, rng);
    },
    "two forests", 20270102u);
  MultinomialSpec categories;
  categories.numCategories = K;
  categories.counts = counts.data();
  categories.trials = trials.data();
  categories.forest.numTrees = 6;
  runGammaBlockArm(
    [&](ext_rng** rng) {
      return std::make_unique<S>(data.x.data(), n, p, options, categories, rng);
    },
    "multinomial", 20270103u);
}

/// The predictor paths over a constant leaf, and over a variance forest
/// when \p options asks for one: setPredictor forced and not, the per-row
/// update, and a state recorded on another grid installed with its splits
/// moved onto this one; with more than one chain, the forced tree refresh
/// and the data replacement too, so a throw in one chain finds another the
/// store has moved under. The samplers hold test rows, whose codes follow
/// the grids.
void runPredictorArms(const HarnessData& data, SamplerOptions options,
                      const std::string& name, std::uint32_t seed) {
  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<ext_rng*> rngs;
  auto make = [&]() {
    std::vector<ext_rng*> own;
    for (std::size_t c = 0; c < options.numChains; ++c) {
      ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, seed + static_cast<std::uint32_t>(c));
      rngs.push_back(rng);
      own.push_back(rng);
    }
    auto sampler =
      makeHarnessSampler<ConstantGaussianLeaf>(data, options, own.data());
    sampler->setTestPredictors(data.x.data(), HarnessData::n);
    return sampler;
  };
  MovedData moved(data);
  SamplerStateData grown, otherGrid;
  {
    auto sampler = make();
    Results none;
    sampler->run(5, 0, none);
    sampler->getState(grown);
    moved.setCutPoints(*sampler, data);
    sampler->run(2, 0, none);
    sampler->getState(otherGrid);
  }
  report(failEachAllocation(
           make, grown,
           [&](S& s) { s.setPredictor(moved.x.data(), true, false); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a forced setPredictor, " + name);
  report(failEachAllocation(
           make, grown,
           [&](S& s) { s.setPredictor(moved.x.data(), false, false); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a setPredictor, " + name);
  report(failEachAllocation(
           make, grown,
           [&](S& s) { s.setPredictor(moved.x.data(), true, true); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a forced setPredictor with new grids, " + name);
  // from the 7 and 5 cuts setCutPoints gave, so the grids derived again are
  // longer than the ones they replace
  auto makeFewCuts = [&]() {
    auto sampler = make();
    moved.setCutPoints(*sampler, data);
    return sampler;
  };
  report(failEachAllocation(
           makeFewCuts, otherGrid,
           [&](S& s) { s.setPredictor(moved.x.data(), true, true); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a forced setPredictor growing the grids, " +
           name);
  report(failEachAllocation(
           make, grown,
           [&](S& s) { s.setPredictor(moved.x.data(), false, true); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a setPredictor with new grids, " + name);
  // a tree whose splits have moved when the update throws stays on them
  report(failEachAllocation(
           makeFewCuts, otherGrid,
           [&](S& s) {
             s.setPredictor(moved.x.data(), false, true, SplitPlacement::byValue);
           },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a setPredictor that moves splits by value, " +
           name);
  report(failEachAllocation(
           make, grown,
           [&](S& s) {
             bool installed[HarnessData::n] = {};
             (void) s.updatePredictorPerObservation(moved.column.data(), 0,
                                                    installed);
           },
           RowsIn::ownStore, data.x.data()),
         "allocation failure in a per-row predictor update, " + name);
  report(failEachAllocation(
           make, grown,
           [&](S& s) { (void) s.setState(otherGrid, data.x.data()); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a state install across grids, " + name);
  std::vector<std::pair<std::size_t, int>> live;
  for (std::size_t c = 0; c < options.numChains; ++c)
    live.push_back({c, -1});
  auto acrossGrids = [&](S& s) {
    return s.installForests(otherGrid, live, data.x.data());
  };
  report(failEachAllocation(make, grown, acrossGrids, RowsIn::ownStore,
                            data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a warm start across grids, " + name);
  checkFailuresLeaveTheTwin(make, grown, acrossGrids,
                            "allocation failure in a warm start across "
                            "grids, " + name);
  if (options.numChains > 1) {
    SamplerStateData stumps;
    make()->getState(stumps);
    checkInstallFaultsLeaveTheTwin(
      make, stumps,
      [&](S& s) { return s.installForests(grown, live, data.x.data()); },
      "warm start, " + name);
    checkInstallFaultsLeaveTheTwin(make, grown, acrossGrids,
                                   "warm start across grids, " + name);
  }
  if (options.numChains > 1) {
    report(failEachAllocation(
             make, grown, [&](S& s) { moved.setCutPoints(s, data); },
             RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
           "allocation failure in a forced tree refresh, " + name);
    report(failEachAllocation(
             make, grown, [&](S& s) { moved.setData(s); },
             RowsIn::ownStore, data.x.data(), nullptr,
             moved.replaced.data()),
           "allocation failure in a data replacement, " + name);
  }
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// A constant leaf with a variance forest: a sweep of births and deaths from
/// stumps, the variance forest's prior draw, a state's install and a grow
/// from the root, the variance surface checked with the fits.
void runVarianceArms(const HarnessData& data,
                     const std::string& name = "variance forest") {
  SamplerOptions options;
  options.numVarianceTrees = 3;
  options = birthsAndDeaths(options);
  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<ext_rng*> rngs;
  const std::uint32_t seed = 20261121u;
  auto makeFrom = [&](std::uint32_t from) {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, from);
    rngs.push_back(rng);
    return makeHarnessSampler<ConstantGaussianLeaf>(data, options,
                                                    &rngs.back());
  };
  auto make = [&]() { return makeFrom(seed); };
  auto sampler = make();
  check(sampler->chain(0).hasVarianceForest(),
        "allocation failure, variance forest: the sampler has one");
  SamplerStateData stumps, grown;
  sampler->getState(stumps);
  Results none;
  sampler->run(5, 0, none);
  sampler->getState(grown);
  if (!data.xTest.empty())
    report(failEachAllocation(make, stumps, sweepTestRows<S>),
           "allocation failure in a sweep that fits test rows, " + name);
  report(failEachAllocation(make, grown,
                            [](S& s) { s.sampleVarianceForestFromPrior(); }),
         "allocation failure in a variance prior draw, " + name);
  report(failEachAllocation(make, stumps,
                            [&](S& s) { s.setState(grown, nullptr); }),
         "allocation failure in a state install, " + name);
  report(failEachAllocation(make, grown, [](S& s) { s.growFromRoot(1); }),
         "allocation failure in a grow from the root, " + name);
  MovedData moved(data);
  report(failEachAllocation(
           make, grown, [&](S& s) { moved.setCutPoints(s, data); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a forced tree refresh, " + name);
  report(failEachAllocation(
           make, grown, [&](S& s) { moved.setData(s); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.replaced.data()),
         "allocation failure in a data replacement, " + name);
  report(failEachAllocation(make, grown,
                            [&](S& s) {
                              s.setTestPredictors(moved.replaced.data(),
                                                  HarnessData::n);
                            }),
         "allocation failure in a test data replacement, " + name);
  auto squeezedMake = [&]() { return moved.makeSqueezed(make); };
  SamplerStateData repaired;
  check(someSeedServes(seed, [&](std::uint32_t from) {
          auto s = makeFrom(from);
          s->run(5, 0, none);
          s->getState(repaired);
          return moved.installRepairs(make, repaired);
        }),
        "allocation failure in a repairing state install, variance forest: "
        "the install repairs a tree");
  report(failEachAllocation(
           squeezedMake, stumps,
           [&](S& s) { s.setState(repaired, moved.squeezed.data()); },
           RowsIn::ownStore, moved.squeezed.data()),
         "allocation failure in a repairing state install, " + name);
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// Sweeps over a variance forest, failed at each allocation, from
/// \p numSeeds seeds: whether an accepted death, change or swap of a variance
/// tree meets a failure before its leaves are drawn is the seed's, so one
/// seed can miss it. Births and deaths from stumps; every move \p options
/// give, from the trees 5 sweeps grow.
void runVarianceSweepArms(const HarnessData& data, SamplerOptions options,
                          std::uint32_t numSeeds, const std::string& name) {
  using S = Sampler<ConstantGaussianLeaf>;
  options.numVarianceTrees = 3;
  const SamplerOptions births = birthsAndDeaths(options);
  auto sweep = [](S& s) {
    Results none;
    s.run(0, 2, none);
  };
  for (std::uint32_t seed = 20261224u; seed < 20261224u + numSeeds; ++seed) {
    std::vector<ext_rng*> rngs;
    auto makeWith = [&](const SamplerOptions& with) {
      std::vector<ext_rng*> own;
      for (std::size_t c = 0; c < with.numChains; ++c) {
        ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
        ext_rng_setSeed(rng, seed + 1000u * static_cast<std::uint32_t>(c));
        rngs.push_back(rng);
        own.push_back(rng);
      }
      return makeHarnessSampler<ConstantGaussianLeaf>(data, with, own.data());
    };
    auto makeBirths = [&]() { return makeWith(births); };
    auto makeEvery = [&]() { return makeWith(options); };
    SamplerStateData stumps, grown;
    {
      auto sampler = makeBirths();
      sampler->getState(stumps);
      Results none;
      sampler->run(5, 0, none);
      sampler->getState(grown);
    }
    const std::string where = name + ", seed " + std::to_string(seed);
    report(failEachAllocation(makeBirths, stumps, sweep),
           "allocation failure in a sweep, births and deaths, " + where);
    report(failEachAllocation(makeEvery, grown, sweep),
           "allocation failure in a sweep, every move, " + where);
    for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  }
}

/// The first run to record test fits refused as it takes the room for any of
/// the chains' maps of the test rows' leaves: no chain has drawn, so the
/// sampler stays bit for bit one never asked.
void runTestLeafRoomArm(const HarnessData& data) {
  SamplerOptions options;
  options.numChains = 2;
  options.numVarianceTrees = 3;
  std::vector<ext_rng*> rngs;
  auto started = [&]() {
    for (std::uint32_t c = 0; c < 2; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), 20261230u + 1000u * c);
    }
    auto sampler = makeHarnessSampler<ConstantGaussianLeaf>(
      data, options, &rngs[rngs.size() - 2]);
    Results none;
    sampler->run(3, 0, none);
    return sampler;
  };
  auto mapsHeld = [](auto& sampler) {
    std::size_t held = 0;
    for (std::size_t c = 0; c < sampler.numChains(); ++c)
      TestPeer::eachTestLeafMap(sampler.chain(c), [&](const auto& map,
                                                      const auto&) {
        held += map.leafOf().numRows() > 0 ? 1 : 0;
      });
    return held;
  };
  const Twin twin(*started());
  const std::size_t numMaps = 4;
  std::vector<long> refused(numMaps, 0);
  long failed = 0, twins = 0;
  bool otherException = false, reached = true;
  for (long n = 1; reached; ++n) {
    auto sampler = started();
    std::vector<double> fits(2 * HarnessData::numTest), variances(fits.size());
    Results results;
    results.testFits = fits.data();
    results.varianceTestFits = variances.data();
    if (!failsAt(n, [&]() { sampler->run(0, 1, results); }, otherException,
                 reached))
      continue;
    const std::size_t held = mapsHeld(*sampler);
    if (held == numMaps) continue;
    ++refused[held];
    ++failed;
    twins += isTheTwin(*sampler, twin) ? 1 : 0;
  }
  check(!otherException &&
          std::all_of(refused.begin(), refused.end(),
                      [](long times) { return times > 0; }),
        "allocation failure at the test rows' maps: each of them is refused");
  check(twins == failed,
        "allocation failure at the test rows' maps: no chain has drawn");
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// The monotone leaf's settle: a grown tree's leaf values put out of the
/// order, as a move a failure stops part way can leave a new leaf's slot,
/// then settled with that tree in flight. Its leaves are back in order, the
/// totals are the trees' and the next sweep keeps both.
void runMonotoneSettleArm(const HarnessData& data) {
  const std::int8_t directions[] = {1, 0};
  SamplerOptions options = birthsAndDeaths(SamplerOptions());
  options.monotoneDirections = directions;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261122u);
  auto sampler =
    makeHarnessSampler<MonotoneConstantGaussianLeaf>(data, options, &rng);
  Results none;
  sampler->run(5, 0, none);
  auto& chain = sampler->chain(0);
  std::size_t numTrees = chain.numTreesInForest(0), found = numTrees;
  for (std::size_t t = 0; t < numTrees && found == numTrees; ++t)
    for (double sign : {1.0, -1.0}) {
      std::vector<double>& mu = TestPeer::muByTree(chain, t);
      std::vector<double> kept = mu;
      for (std::size_t i = 0; i < mu.size(); ++i)
        mu[i] = (i % 2 == 0 ? -sign : sign) * static_cast<double>(i + 1);
      if (!TestPeer::monotoneLeavesInOrder(chain)) {
        found = t;
        break;
      }
      mu = kept;
    }
  check(found < numTrees,
        "allocation failure, monotone settle: a tree's leaves leave the order");
  TestPeer::settleTreeInFlight(chain, 0, found);
  check(TestPeer::monotoneLeavesInOrder(chain) &&
          totalsAreTheTrees(*sampler, 1e-12),
        "allocation failure, monotone settle: the tree in flight is back in "
        "order and the totals are the trees'");
  sampler->run(0, 1, none);
  check(TestPeer::monotoneLeavesInOrder(chain) &&
          totalsAreTheTrees(*sampler, 1e-9),
        "allocation failure, monotone settle: the next sweep keeps both");
  printf("ok: allocation failure, monotone settle\n");
  ext_rng_destroy(rng);
}

/// A tree's mask-pool compaction under each allocation failure it meets: two
/// live pooled rules stored past garbage, so the copy moves both, and a
/// failure part way through it would leave a rule pointing into a pool never
/// swapped in. After each failure every rule reads the words it held.
void runMaskPoolCompactionArm() {
  const std::size_t n = 60, K = 70;  // past 63 categories: two pooled words
  std::vector<double> x(n), y(n);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((i * 37) % K);
    y[i] = static_cast<double>(i % 5);
  }
  const ColumnKind types[] = {ColumnKind::categorical};
  ColumnStore store;
  check(store.build(x.data(), n, 1, 10, false, types) &&
          store.columnIsPooled(0),
        "allocation failure, mask pool: the factor's masks are pooled");
  // the root sends categories 1 and 40 right, its left child 2 and 3
  auto grow = [&](RowedTree& tree) {
    tree.initialize(n);
    for (int g = 0; g < 200; ++g) tree.allocateMask(2);
    std::int32_t node = 0;
    for (std::uint32_t first : {1u, 2u}) {
      std::size_t offset = tree.allocateMask(2);
      std::uint64_t* words = tree.mutableMaskWordsFor(offset);
      maskSetBit(words, first);
      maskSetBit(words, first == 1u ? 40u : 3u);
      Rule rule;
      rule.variableIndex = 0;
      rule.setMaskOffset(offset);
      tree.birth(store, node, rule, y.data(), nullptr);
      node = tree.at(node).leftChild;
    }
  };
  auto ruleWords = [](const Tree& tree) {
    std::vector<std::uint64_t> words;
    for (std::int32_t i : {0, tree.at(0).leftChild}) {
      const std::uint64_t* w = tree.maskWordsFor(tree.at(i).rule);
      words.insert(words.end(), w, w + 2);
    }
    return words;
  };
  long allocations = 0;
  {
    RowedTree tree;
    grow(tree);
    std::vector<std::uint64_t> before = ruleWords(tree);
    allocations =
      countAllocations([&]() { tree.compactMaskPoolIfNeeded(store); });
    check(tree.maskPool.size() == 4 && ruleWords(tree) == before,
          "allocation failure, mask pool: the compaction keeps the two live "
          "masks");
  }
  long failed = 0, intact = 0;
  bool otherException = false;
  for (long k = 1; k <= allocations; ++k) {
    RowedTree tree;
    grow(tree);
    std::vector<std::uint64_t> before = ruleWords(tree);
    bool reached = false;
    if (!failsAt(k, [&]() { tree.compactMaskPoolIfNeeded(store); },
                 otherException, reached))
      continue;
    ++failed;
    if (ruleWords(tree) == before) ++intact;
  }
  check(allocations > 0 && failed == allocations && !otherException,
        "allocation failure, mask pool: each failure reaches the caller");
  check(intact == failed, "allocation failure, mask pool: after each failure "
                          "every rule reads the words it held");
  printf("ok: allocation failure in a mask-pool compaction (%ld allocations, "
         "%ld failures reached the caller)\n", allocations, failed);
}

/// The harness's rows with column 1 a factor of 60000 declared categories,
/// 40 of them observed, which the response follows. Past 63 categories a
/// rule's mask lives in its tree's pool, 938 words a rule here, so a tree's
/// first accepted split on the factor crosses the pool's first high-water
/// mark and the sweep compacts the pool between that move and the tree's
/// leaf map catching up with it.
HarnessData pooledHarnessData() {
  HarnessData data;
  const std::size_t n = HarnessData::n;
  for (std::size_t i = 0; i < n; ++i) {
    double level = static_cast<double>((i * 7) % 40);
    data.x[n + i] = level;
    data.y[i] = data.x[i] + 2.0 * std::sin(level) +
                0.1 * std::cos(static_cast<double>(i));
  }
  return data;
}

/// Sweeps on the pooled factor's rows, of births, deaths and changes: a
/// failure in the compaction leaves an accepted move's tree ahead of its leaf
/// map, which the settle marks for a rebuild at the tree's next draw, and a
/// variance tree ahead of its factors were it run before they are drawn. The
/// first step is from stumps, as many sweeps as a tree of the forest asked of,
/// the variance forest where the sampler has one, takes to split on the
/// factor; the second, of four sweeps, is from there, where a change or a
/// death puts rows of two leaves in one.
void runPooledFactorArm(std::size_t numVarianceTrees, std::uint32_t seed,
                        std::string name) {
  HarnessData data = pooledHarnessData();
  const ColumnKind types[HarnessData::p] = {ColumnKind::numeric,
                                            ColumnKind::categorical};
  const std::uint32_t counts[HarnessData::p] = {0, 60000};
  SamplerOptions options;
  options.predictors.columnTypes = types;
  options.predictors.categoryCounts = counts;
  options.numVarianceTrees = numVarianceTrees;
  options.birthOrDeathProbability = 0.5;
  options.changeProbability = 0.5;
  options.swapProbability = 0.0;
  name += ", seed " + std::to_string(seed);
  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<ext_rng*> rngs;
  auto make = [&]() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, seed);
    rngs.push_back(rng);
    return makeHarnessSampler<ConstantGaussianLeaf>(data, options,
                                                    &rngs.back());
  };
  SamplerStateData stumps, split;
  std::size_t numSweeps = 0;
  bool splits = false;
  {
    auto sampler = make();
    check(sampler->data().columnIsPooled(1),
          "allocation failure, pooled factor: the factor's masks are pooled");
    sampler->getState(stumps);
    auto& chain = sampler->chain(0);
    while (!splits && numSweeps < 50) {
      Results none;
      sampler->run(0, 1, none);
      ++numSweeps;
      std::vector<std::uint32_t> census;
      std::vector<std::size_t> splitting;
      if (numVarianceTrees > 0)
        chain.varianceTreesSplittingOnColumn(1, census, splitting);
      else
        chain.treesSplittingOnColumn(0, 1, census, splitting);
      splits = !splitting.empty();
    }
    sampler->getState(split);
  }
  check(splits,
        ("allocation failure, pooled factor, " + name +
         ": the step splits on the factor").c_str());
  report(failEachAllocation(make, stumps,
                            [&](S& s) {
                              Results none;
                              s.run(0, numSweeps, none);
                            }),
         "allocation failure in a sweep, a pooled factor, " + name);
  report(failEachAllocation(make, split,
                            [](S& s) {
                              Results none;
                              s.run(0, 4, none);
                            }),
         "allocation failure in a sweep, trees on a pooled factor, " + name);

  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// A multinomial sampler's whole-data replacement at another row count,
/// with weights and a category offset: every allocation the swap makes fails
/// in turn, each failure is a bad_alloc, and the sampler it leaves is
/// destroyed. No settle is pinned: a coupling's per-row buffers are sized at
/// either count.
void runMultinomialSetDataArm(const HarnessData& data) {
  constexpr std::size_t K = 3, nNew = 53;
  const std::size_t n = HarnessData::n, p = HarnessData::p;
  auto countsFor = [](std::size_t rows, std::vector<int>& counts,
                      std::vector<double>& trials) {
    counts.assign(rows * K, 0);
    trials.assign(rows, 0);
    for (std::size_t i = 0; i < rows; ++i) {
      trials[i] = 1 + static_cast<int>(i % 2);
      counts[((i * 7) % K) * rows + i] += 1;
      counts[((i * 5) % K) * rows + i] += trials[i] - 1;
    }
  };
  std::vector<int> counts, newCounts;
  std::vector<double> trials, newTrials;
  countsFor(n, counts, trials);
  countsFor(nNew, newCounts, newTrials);
  std::vector<double> newX(nNew * p), weights(nNew), offset(nNew * K);
  for (std::size_t m = 0; m < newX.size(); ++m)
    newX[m] = static_cast<double>((m * 13) % 29) / 29.0;
  for (std::size_t i = 0; i < nNew; ++i) weights[i] = 1.0 + (i % 3);
  for (std::size_t m = 0; m < offset.size(); ++m)
    offset[m] = 0.1 * static_cast<double>(m % 7) - 0.3;
  CategoryCounts view{newCounts.data(), newTrials.data(), offset.data()};
  DataReplacement replacement;
  replacement.categoryCounts = &view;

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  auto make = [&]() {
    ext_rng_setSeed(rng, 20261211u);
    SamplerOptions options;
    options.keepTrees = true;
    options.numSamplesToStore = 2;
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 4;
    auto sampler = std::make_unique<Sampler<ConstantGaussianLeaf>>(
      data.x.data(), n, p, options, spec, &rng);
    Results none;
    sampler->run(3, 2, none);
    return sampler;
  };
  auto swap = [&](Sampler<ConstantGaussianLeaf>& s) {
    (void) s.setData(newX.data(), nullptr, nNew, weights.data(), nullptr,
                     nullptr, 0, nullptr, replacement);
  };
  long allocations;
  {
    auto sampler = make();
    allocations = countAllocations([&]() { swap(*sampler); });
  }
  long failed = 0;
  bool otherException = false;
  for (long k = 1; k <= allocations; ++k) {
    auto sampler = make();
    bool reached = false;
    if (failsAt(k, [&]() { swap(*sampler); }, otherException, reached))
      ++failed;
  }
  if (allocations > 0 && failed > 0 && !otherException)
    printf("ok: allocation failure in a multinomial data replacement at "
           "another row count (%ld allocations, %ld failures)\n",
           allocations, failed);
  else
    check(false,
          "allocation failure in a multinomial data replacement at another "
          "row count: each is a bad_alloc, and the sampler it leaves is "
          "destroyed");
  ext_rng_destroy(rng);
}

/// A multinomial sampler's test rows under each allocation failure: a sweep
/// from stumps that fits them, the test rows replaced, and the grids moved,
/// over a forest a category.
void runMultinomialTestRowsArm(const HarnessData& data) {
  using S = Sampler<ConstantGaussianLeaf>;
  constexpr std::size_t K = 3;
  const std::size_t n = HarnessData::n;
  std::vector<int> counts(n * K, 0);
  std::vector<double> trials(n, 1);
  for (std::size_t i = 0; i < n; ++i)
    counts[(data.x[i] < 0.3 ? 0 : data.x[i] < 0.6 ? 1 : 2) * n + i] = 1;
  std::vector<ext_rng*> rngs;
  auto make = [&]() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20261225u);
    rngs.push_back(rng);
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 3;
    auto sampler = std::make_unique<S>(data.x.data(), n, HarnessData::p,
                                       SamplerOptions(), spec, &rngs.back());
    sampler->setTestPredictors(data.xTest.data(), HarnessData::numTest);
    return sampler;
  };
  SamplerStateData stumps, grown;
  {
    auto sampler = make();
    sampler->getState(stumps);
    Results none;
    sampler->run(5, 0, none);
    sampler->getState(grown);
  }
  const MovedData moved(data);
  report(failEachAllocation(make, stumps, sweepTestRows<S>),
         "allocation failure in a sweep that fits test rows, multinomial");
  report(failEachAllocation(make, grown,
                            [&](S& s) {
                              s.setTestPredictors(moved.replaced.data(), n);
                            }),
         "allocation failure in a test data replacement, multinomial");
  report(failEachAllocation(
           make, grown, [&](S& s) { moved.setCutPoints(s, data); },
           RowsIn::ownStore, data.x.data(), nullptr, moved.x.data()),
         "allocation failure in a forced tree refresh, multinomial");
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// So many rows that the four trees of a harness sampler's chain are worth two
/// threads (threadsFor).
std::vector<double> rowsWorthTwoThreads() {
  constexpr std::size_t numRows = 32736, p = HarnessData::p;
  std::vector<double> rows(numRows * p);
  for (std::size_t i = 0; i < numRows * p; ++i)
    rows[i] = static_cast<double>((i * 37) % numRows) / numRows;
  return rows;
}

/// A prediction on two workers: an allocation that fails in either reaches the
/// caller as a bad_alloc in a prediction failure's words, and one that fails on
/// the calling thread as the library's own. Two chains that keep no draws, one
/// for each worker, which flattens its trees into scratch of its own; a kept
/// draw's trees are read as they are.
void runPredictArm(const HarnessData& data) {
  SamplerOptions options;
  options.numChains = 2;
  ext_rng* rngs[2];
  for (std::uint32_t c = 0; c < 2; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 20261223u + c);
  }
  auto sampler = makeHarnessSampler<ConstantGaussianLeaf>(data, options, rngs);
  Results none;
  sampler->run(4, 0, none);
  const std::vector<double> rows = rowsWorthTwoThreads();
  const std::size_t numRows = rows.size() / HarnessData::p;
  std::vector<double> out(numRows * 2);
  SamplerBase& base = *sampler;
  auto predict = [&]() { base.predict(rows.data(), numRows, 2, out.data()); };
  const long allocations = countAllocations(predict);
  const bool fannedOut = predictPartition().numWorkers == 2;
  long fromWorkers = 0, failed = 0;
  bool otherException = false;
  for (long k = 1; k <= allocations; ++k) {
    bool reached = false;
    std::string message;
    if (failsAt(k, predict, otherException, reached, &message)) {
      ++failed;
      if (message == "prediction failed: std::bad_alloc") ++fromWorkers;
    }
  }
  if (fannedOut && fromWorkers > 0 && !otherException)
    printf("ok: allocation failure in a threaded prediction (%ld allocations, "
           "%ld failures, %ld in a worker)\n",
           allocations, failed, fromWorkers);
  else
    check(false, "allocation failure in a threaded prediction: a worker's is "
                 "a bad_alloc on the calling thread");
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// What a pool holds, however many sweeps it has seen: the garbage accepted
/// moves leave behind stays under the high-water mark, four times what was
/// live at the last compaction, in a mean forest and a variance forest
/// alike. How many rules on the factor a tree comes to hold is the seed's, so
/// the mark is taken from the most any tree of the forest held, and a move
/// adds a few before the next look.
void runMaskPoolBoundArm() {
  HarnessData data = pooledHarnessData();
  const ColumnKind types[HarnessData::p] = {ColumnKind::numeric,
                                            ColumnKind::categorical};
  const std::uint32_t counts[HarnessData::p] = {0, 60000};
  SamplerOptions options;
  options.predictors.columnTypes = types;
  options.predictors.categoryCounts = counts;
  options.numVarianceTrees = 3;
  options.birthOrDeathProbability = 0.5;
  options.changeProbability = 0.5;
  options.swapProbability = 0.0;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 20261224u);
  auto sampler =
    makeHarnessSampler<ConstantGaussianLeaf>(data, options, &rng);
  constexpr std::size_t wordsPerRule = 938;
  std::size_t largest[2] = {0, 0}, live[2] = {0, 0};
  auto look = [&](const Tree& tree, std::size_t kind) {
    std::size_t words = 0;
    std::vector<std::int32_t> internal;
    tree.fillNotBottom(0, internal);
    for (std::int32_t node : internal)
      if (tree.at(node).rule.variableIndex == 1) words += wordsPerRule;
    live[kind] = std::max(live[kind], words);
    largest[kind] = std::max(largest[kind], tree.maskPool.size());
  };
  Results none;
  for (int sweep = 0; sweep < 400; ++sweep) {
    sampler->run(0, 1, none);
    const auto& chain = sampler->chain(0);
    for (std::size_t t = 0; t < chain.numTrees(); ++t)
      look(TestPeer::forestTree(chain, 0, t), 0);
    for (const Tree& tree : TestPeer::varianceForest(chain).trees)
      look(tree, 1);
  }
  const char* const kinds[2] = {"mean", "variance"};
  for (std::size_t kind = 0; kind < 2; ++kind) {
    const std::size_t bound = 4 * live[kind] + 4 * wordsPerRule;
    check(live[kind] > 0 && largest[kind] <= bound,
          (std::string("mask pool: a ") + kinds[kind] +
           " tree's stays bounded over many sweeps")
            .c_str());
    printf("ok: a %s tree's mask pool bounded over 400 sweeps (at most %zu "
           "words of %zu)\n", kinds[kind], largest[kind], bound);
  }
  ext_rng_destroy(rng);
}

/// Four columns: a number complete in x, a five-level factor, a factor of 70
/// levels, whose masks are pooled, and a number missing in some rows; moved
/// moves rows of each and is the first to miss a value in the first three.
/// A rule on a column that first misses a value draws the side those rows
/// take, which an update that fails has to undo or never do.
struct MissingData {
  static constexpr std::size_t n = 80, p = 4;
  const ColumnKind types[p] = {ColumnKind::numeric, ColumnKind::categorical,
                               ColumnKind::categorical, ColumnKind::numeric};
  const std::uint32_t levels[p] = {0, 5, 70, 0};
  std::vector<double> x, moved, refused, y, y2, half, active, counts, z;
  MissingData()
    : x(n * p), y(n), y2(n), half(n), active(n), counts(n), z(n) {
    const double na = std::numeric_limits<double>::quiet_NaN();
    auto at = [](std::size_t i, std::size_t step, std::size_t size) {
      return static_cast<double>((i * step + i / 7) % size);
    };
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = at(i, 37, 40) / 40.0;
      x[n + i] = at(i, 3, 5);
      x[2 * n + i] = at(i, 11, 40);
      x[3 * n + i] = i % 9 == 4 ? na : at(i, 13, 20) / 20.0;
      y[i] = 2.0 * x[i] + 0.6 * x[n + i] + std::sin(x[2 * n + i]) +
             (i % 9 == 4 ? 1.5 : x[3 * n + i]) +
             0.1 * std::cos(static_cast<double>(i));
      y2[i] = y[i] + 0.3 * std::cos(static_cast<double>(3 * i));
      half[i] = i % 2 == 0 ? 1.0 : 0.5;
      active[i] = i % 13 == 0 ? 0.0 : 1.0;
      counts[i] = std::floor(std::max(0.0, y[i]));
      z[i] = static_cast<double>(i % 2);
    }
    moved = x;
    for (std::size_t i = 0; i < n; ++i) {
      if (i % 5 == 0) moved[i] = x[(i + 1) % n];
      if (i % 7 == 0) moved[n + i] = x[n + (i + 3) % n];
      if (i % 6 == 0) moved[2 * n + i] = x[2 * n + (i + 5) % n];
      for (std::size_t j = 0; j < 3; ++j)
        if (i % 11 == 2 + 3 * j) moved[j * n + i] = na;
      if (i % 4 == 0) moved[3 * n + i] = 0.35;
    }
    // below every value x has, so that a grid derived again has a cut before
    // the old ones and each rule on it moves
    moved[1] = -0.5;
    // every row of the numbers at one value empties the leaves past it
    refused = moved;
    for (std::size_t j : {std::size_t{0}, std::size_t{3}})
      for (std::size_t i = 0; i < n; ++i)
        refused[j * n + i] = i % 11 == 5 ? na : 0.5;
  }
  /// Two chains of six trees over the four columns, four draws kept.
  SamplerOptions options() const {
    SamplerOptions options;
    options.numTrees = 6;
    options.numChains = 2;
    options.numThreads = 1;
    options.keepTrees = true;
    options.numSamplesToStore = 4;
    options.predictors.columnTypes = types;
    options.predictors.categoryCounts = levels;
    return options;
  }
};

/// The generators an arm's samplers borrow, given back at its end.
class HarnessRngs {
public:
  HarnessRngs() = default;
  HarnessRngs(const HarnessRngs&) = delete;
  HarnessRngs& operator=(const HarnessRngs&) = delete;
  ~HarnessRngs() {
    for (ext_rng* rng : all_) ext_rng_destroy(rng);
  }
  /// \p numChains new ones, seeded from \p seed, good until the next call.
  ext_rng** next(std::uint32_t seed, std::size_t numChains) {
    for (std::size_t c = 0; c < numChains; ++c) {
      all_.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(all_.back(),
                      seed + 100u * static_cast<std::uint32_t>(c));
    }
    return all_.data() + (all_.size() - numChains);
  }

private:
  std::vector<ext_rng*> all_;
};

/// \p numSweeps sweeps of what \p makeSwept makes, whose test fits go to \p
/// fits, with each allocation refused. One that starts a thread costs the run
/// nothing but time: some such run ends, and each that does with the fits of a
/// run refused none.
template <typename Make>
void checkRefusedThread(const std::string& name, const Make& makeSwept,
                        std::size_t numSweeps, std::vector<double>& fits,
                        Failing failing) {
  Results results;
  results.testFits = fits.data();
  const auto sweep = [&](auto& s) { s.run(0, numSweeps, results); };
  std::fill(fits.begin(), fits.end(), 0.0);
  auto whole = makeSwept();
  const long allocations = countAllocations([&]() { sweep(*whole); });
  const std::vector<double> wholeFits = fits;
  long absorbed = 0, same = 0;
  bool otherException = false;
  for (long n = 1; n <= allocations; ++n) {
    auto sampler = makeSwept();
    std::fill(fits.begin(), fits.end(), 0.0);
    bool reached = false;
    if (failsAt(n, [&]() { sweep(*sampler); }, otherException, reached,
                nullptr, failing) || !reached)
      continue;
    ++absorbed;
    same += fits == wholeFits;
  }
  check(absorbed > 0 && same == absorbed && !otherException,
        (name + ": a thread refused leaves the fits as they were").c_str());
}

/// A sweep of two chains, a thread for each, with each allocation refused.
void runChainThreadsArm(const HarnessData& data) {
  SamplerOptions options = birthsAndDeaths(SamplerOptions());
  options.numChains = options.numThreads = 2;
  HarnessRngs rngs;
  auto makeSwept = [&]() {
    auto sampler = makeHarnessSampler<ConstantGaussianLeaf>(
      data, options, rngs.next(20270101u, 2));
    sampler->setTestPredictors(data.x.data(), data.n);
    Results none;
    sampler->run(5, 0, none);
    sampler->releaseThreads();
    return sampler;
  };
  std::vector<double> fits(2 * data.n, 0.0);
  checkRefusedThread(
    "allocation failure in a sweep of two chains on two threads", makeSwept, 1,
    fits, Failing::one);
}

/// Two sweeps whose test rows two threads share, with each allocation refused,
/// alone and with every later one.
void runTestRowThreadsArm(const HarnessData& data) {
  using S = Sampler<ConstantGaussianLeaf>;
  const std::string name =
    "allocation failure in a sweep whose test rows two threads share";
  SamplerOptions options = birthsAndDeaths(SamplerOptions());
  options.numThreads = 2;
  const std::vector<double> rows = rowsWorthTwoThreads();
  const std::size_t numRows = rows.size() / HarnessData::p;
  HarnessRngs rngs;
  auto make = [&]() {
    auto sampler = makeHarnessSampler<ConstantGaussianLeaf>(
      data, options, rngs.next(20261231u, 1));
    sampler->setTestPredictors(rows.data(), numRows);
    return sampler;
  };
  std::vector<double> fits(2 * numRows, 0.0);
  Results results;
  results.testFits = fits.data();
  SamplerStateData stumps;
  make()->getState(stumps);
  report(failEachAllocation(make, stumps,
                            [&](S& s) { s.run(0, 2, results); }),
         name);
  check(testFitPartition.numWorkers.load() == 2,
        (name + ": they are split over two").c_str());

  // swept first, so that a sweep takes no memory after its thread's
  auto makeSwept = [&]() {
    auto sampler = make();
    Results none;
    sampler->run(5, 0, none);
    return sampler;
  };
  checkRefusedThread(name, makeSwept, 2, fits, Failing::one);
  // one sweep, since a second needs memory for its own trees
  checkRefusedThread(name + ", and every later one", makeSwept, 1, fits,
                     Failing::everyLater);
}

/// The updates of the predictors that promise the sampler whole, over
/// MissingData, on samplers \p make builds: each row by row, a whole matrix
/// taken, refused and with its grids derived again, and some columns. Each
/// starts from a state restored, from a new sampler and from trees drawn from
/// the prior: no sweep has sized the last two's scratch, so the update has to.
/// With \p pairs, two samplers updated jointly too.
template <typename Make>
void runWholeUpdateArms(const MissingData& data, Make&& make, bool pairs,
                        const std::string& name) {
  constexpr std::size_t n = MissingData::n;
  using S = typename std::invoke_result_t<Make, std::uint32_t>::element_type;
  auto first = [&]() { return make(0u); };
  SamplerStateData start;
  Results none;
  {
    auto sampler = first();
    sampler->run(15, 3, none);
    sampler->getState(start);
  }
  const double* moved = data.moved.data();
  bool installed[n];
  auto column = [&](std::size_t j) {
    return [&, j](S& s) {
      (void) s.updatePredictorPerObservation(moved + j * n, j, installed);
    };
  };
  const std::pair<const char*, std::function<void(S&)>> starts[] = {
    {"", [&](S& s) { s.setState(start, nullptr); }},
    {", new", [](S&) {}},
    {", trees from the prior", [](S& s) { s.sampleTreesFromPrior(); }}};
  for (const auto& [suffix, begin] : starts) {
    auto started = [&]() {
      auto sampler = first();
      begin(*sampler);
      return sampler;
    };
    const std::string which = ", " + name + suffix;
    for (std::size_t j = 0; j < MissingData::p; ++j)
      checkFailuresLeaveTheTwin(
        started, column(j),
        "per-row update of column " + std::to_string(j) + which);
    checkFailuresLeaveTheTwin(
      started, [&](S& s) { (void) s.setPredictor(moved, false, false); },
      "setPredictor" + which);
    checkFailuresLeaveTheTwin(
      started,
      [&](S& s) { (void) s.setPredictor(data.refused.data(), false, false); },
      "a refused setPredictor" + which);
    checkFailuresLeaveTheTwin(
      started,
      [&](S& s) {
        (void) s.setPredictor(moved, false, true, SplitPlacement::byValue);
      },
      "setPredictor with new grids" + which);
  }
  if (!pairs) return;

  SamplerStateData other;
  {
    auto sampler = make(50u);
    sampler->run(20, 2, none);
    sampler->getState(other);
  }
  // the second sampler rides in the first's step, and is checked after it
  auto second = [&]() {
    auto sampler = make(50u);
    sampler->setState(other, nullptr);
    return sampler;
  };
  for (std::size_t j : {std::size_t{0}, std::size_t{2}}) {
    const Twin partner(*second());
    std::unique_ptr<S> with;
    auto withPartner = [&]() {
      with = second();
      return first();
    };
    long partners = 0, failed = 0;
    checkFailuresLeaveTheTwin(
      withPartner, start,
      [&](S& s) {
        SamplerBase* both[] = {&s, with.get()};
        const std::size_t columns[] = {j, j};
        try {
          (void) updatePredictorPerObservationJointly(both, 2, moved + j * n,
                                                      columns, installed);
        } catch (const std::bad_alloc&) {
          ++failed;
          if (isTheTwin(*with, partner)) ++partners;
          throw;
        }
      },
      "joint per-row update of column " + std::to_string(j) + ", " + name);
    check(failed > 0 && partners == failed,
          ("joint per-row update of column " + std::to_string(j) + ", " +
           name + ": after each failure the second sampler is as it was too")
            .c_str());
  }
}

/// The predictor updates over MissingData on a variance forest, two forests
/// with amplitudes, and a linear and a monotone leaf.
void runMissingValueArms(const MissingData& data) {
  constexpr std::size_t n = MissingData::n, p = MissingData::p;
  using C = ConstantGaussianLeaf;
  HarnessRngs rngs;
  SamplerOptions options = data.options();
  auto single = [&]<typename L>(std::type_identity<L>,
                                const SamplerOptions& chosen,
                                std::uint32_t seed) {
    return [&, seed](std::uint32_t shift) {
      auto sampler = std::make_unique<Sampler<L>>(
        data.x.data(), data.y.data(), n, p, nullptr, nullptr,
        ResponseFamily::gaussian, 1.0, 3.0, 0.378, chosen,
        rngs.next(seed + shift, chosen.numChains));
      sampler->setTestPredictors(data.moved.data(), n);
      return sampler;
    };
  };
  SamplerOptions variance = options;
  variance.numVarianceTrees = 3;
  runWholeUpdateArms(
    data, single(std::type_identity<C>(), variance, 20261224u), true,
    "a variance forest");

  AmplitudeSpec spec;
  spec.mu.numTrees = 5;
  spec.tau.numTrees = 4;
  spec.z = data.z.data();
  runWholeUpdateArms(
    data,
    [&](std::uint32_t shift) {
      return std::make_unique<Sampler<C>>(
        data.x.data(), data.y.data(), n, p, nullptr, nullptr, 1.0, 3.0, 0.378,
        options, spec, rngs.next(20261225u + shift, 2));
    },
    false, "two forests");

  const std::size_t covariate[] = {0};
  SamplerOptions linear = options;
  linear.leafCovariateColumns = covariate;
  linear.numLeafCovariates = 1;
  runWholeUpdateArms(
    data, single(std::type_identity<LinearGaussianLeaf>(), linear, 20261226u),
    false, "a linear leaf");

  const std::int8_t directions[p] = {1, 0, 0, 0};
  SamplerOptions monotone = birthsAndDeaths(options);
  monotone.monotoneDirections = directions;
  runWholeUpdateArms(
    data,
    single(std::type_identity<MonotoneConstantGaussianLeaf>(), monotone,
           20261227u),
    false, "a monotone leaf");
}

/// A state restored over MissingData: after each failure the kept draws are
/// the ones held before, whole, whichever trees it had reached, so a copy is
/// taken, and the call made again completes. Over trees whose leaf table an
/// install that failed had given up, the settle that follows writes it
/// without allocating. And a run that keeps its draw: the draw is whole or not
/// there when it fails, a leaf's slopes or its block with its tree, so a copy
/// is taken too.
template <typename L>
void runKeptDrawsArm(const MissingData& data, const SamplerOptions& options,
                     const std::string& name) {
  constexpr std::size_t n = MissingData::n, p = MissingData::p;
  using S = Sampler<L>;
  HarnessRngs rngs;
  auto make = [&]() {
    return std::make_unique<S>(data.x.data(), data.y.data(), n, p, nullptr,
                               nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                               0.378, options, rngs.next(20261228u, 2));
  };
  SamplerStateData earlier, start;
  Results none;
  {
    auto sampler = make();
    sampler->run(15, 3, none);
    sampler->getState(earlier);
    sampler->run(2, 2, none);
    sampler->getState(start);
  }
  checkFailuresLeaveACopy(
    make, start, [&](S& s) { (void) s.setState(earlier, nullptr); },
    "a state restored, " + name, MadeAgain::completes);
  checkFailuresLeaveACopy(
    make, start, [&](S& s) { s.run(0, 1, none); },
    "a run keeping its draw, " + name, MadeAgain::goesOn);
}

/// A rank-stored column's updates, which a linear \p L takes as its covariate,
/// failed at each allocation as \p failing has it. One not forced leaves the
/// sampler as it was. A forced one is made again after a failure: the column is
/// one a caller can write, whatever the failure left, its entries are those its
/// codes were read from, which a new grid reads again, and a leaf's covariates
/// are those entries standardized.
template <typename L>
void runSparseColumnArm(const MissingData& data, Failing failing,
                        const std::string& name) {
  constexpr std::size_t n = MissingData::n;
  using S = Sampler<L>;
  struct Column {
    std::vector<int> rows;
    std::vector<double> values;
    int pointers[2] = {0, 0};
    const std::int32_t columnSources[1] = {~0};
    PredictorSource source() const {
      PredictorSource source;
      source.numRows = n;
      source.numColumns = 1;
      source.cscColumnPointers = pointers;
      source.cscRowIndices = rows.data();
      source.cscValues = values.data();
      source.columnSources = columnSources;
      return source;
    }
  } before, after;
  for (std::size_t i = 0; i < n; ++i) {
    if (i % 3 == 0) {
      before.rows.push_back(static_cast<int>(i));
      before.values.push_back(data.x[i] + 0.1);
    }
    if (i % 3 == 0 || i % 8 == 0) {
      after.rows.push_back(static_cast<int>(i));
      after.values.push_back(data.x[i] + 0.15);
    }
  }
  before.pointers[1] = static_cast<int>(before.rows.size());
  after.pointers[1] = static_cast<int>(after.rows.size());
  HarnessRngs rngs;
  SamplerOptions options;
  options.numTrees = 6;
  options.predictors = before.source();
  options.sparseDensityThreshold = 1.0;
  const std::size_t covariate[] = {0};
  if constexpr (VectorLeafModel<L>) {
    options.leafCovariateColumns = covariate;
    options.numLeafCovariates = 1;
  }
  auto make = [&]() {
    auto sampler = std::make_unique<S>(
      nullptr, data.y.data(), n, std::size_t{1}, nullptr, nullptr,
      ResponseFamily::gaussian, 1.0, 3.0, 0.378, options,
      rngs.next(20261229u, 1));
    Results none;
    sampler->run(10, 0, none);
    return sampler;
  };
  checkFailuresLeaveTheTwin(
    make, [&](S& s) { (void) s.setPredictor(after.source(), false, true); },
    "a sparse column's update, " + name, failing);
  auto update = [&](S& s) { (void) s.setPredictor(after.source(), true, true); };
  auto numEntries = [](S& s) {
    return s.data().train.sources[0].slice.numNonzero;
  };
  const std::string label =
    "allocation failure, sparse column, " + name + ": ";
  std::vector<double> held, updated;
  long allocations = 0;
  {
    auto sampler = make();
    check(sampler->data().columnIsSparse(0),
          (label + "it is stored by rank").c_str());
    held = storeValues(sampler->data());
    allocations = countAllocations([&]() { update(*sampler); });
    updated = storeValues(sampler->data());
  }
  long failed = 0, matched = 0, completed = 0;
  bool otherException = false;
  for (long k = 1; k <= allocations; ++k) {
    auto sampler = make();
    bool reached = false;
    if (!failsAt(k, [&]() { update(*sampler); }, otherException, reached,
                 nullptr, failing))
      continue;
    ++failed;
    const std::vector<double> left = storeValues(sampler->data());
    if (((left == held && numEntries(*sampler) == before.rows.size()) ||
         (left == updated && numEntries(*sampler) == after.rows.size())) &&
        TestPeer::leafCovariatesAreStandardized(sampler->chain(0)))
      ++matched;
    update(*sampler);
    Results none;
    sampler->run(0, 1, none);
    if (storeValues(sampler->data()) == updated &&
        TestPeer::treesRouteTheirRows(sampler->chain(0)))
      ++completed;
  }
  check(failed > 0 && matched == failed,
        (label + "after each failure its entries are those its codes, and a "
                 "leaf's covariates, were read from").c_str());
  check(completed == failed && !otherException,
        (label + "the forced update made again completes after each failure")
          .c_str());
  printf("ok: a sparse column's forced update made again, %s (%ld failures)\n",
         name.c_str(), failed);
}

/// A setter of what the rows carry that promises, where an allocation fails in
/// it, every chain as it was: which samplers take it, and the call, which
/// answers whether it was taken.
struct WholeSetter {
  const char* name;
  std::function<bool(const SamplerShape&, const SamplerCapabilities&)> takenBy;
  std::function<bool(SamplerBase&)> call;
};

/// What the setters below install, over MissingData's rows; \p response is
/// another the family takes.
struct SetterValues {
  static constexpr std::size_t n = MissingData::n, K = 3;
  const MissingData& data;
  std::vector<double> response, offset, status, successes, trials, basis,
    categoryOffset, present;
  std::vector<int> counts;
  SetterValues(const MissingData& data_, const std::vector<double>& held)
    : data(data_), response(held.rbegin(), held.rend()), offset(n), status(n),
      successes(n), trials(n, 3.0), basis(3 * n), categoryOffset(n * K),
      present(n, 1.0), counts(n * K, 0) {
    for (std::size_t i = 0; i < n; ++i) {
      offset[i] = 0.7 * std::sin(static_cast<double>(i));
      status[i] = i % 3 != 0;
      // the last row alone is out, by no trials
      if (i + 1 < n) successes[i] = static_cast<double>(i % 4);
      if (i + 1 < n) counts[(i * 7 % K) * n + i] = 1;
    }
    trials[n - 1] = present[n - 1] = 0.0;
    for (std::size_t i = 0; i < basis.size(); ++i)
      basis[i] = 0.5 + 0.2 * static_cast<double>(i % 5);
    for (std::size_t m = 0; m < categoryOffset.size(); ++m)
      categoryOffset[m] = 0.1 * static_cast<double>(m % 7);
  }
};

/// Every setter of the training rows' response, offset, weights and
/// membership: the one list of those that promise what WholeSetter says. The
/// updates of the predictors that promise it are runWholeUpdateArms'.
std::vector<WholeSetter> wholeSetters(const SetterValues& v) {
  using S = SamplerBase;
  using Shape = SamplerShape;
  using Has = SamplerCapabilities;
  auto always = [](const Shape&, const Has&) { return true; };
  auto additive = [](const Shape&, const Has& has) {
    return has.additiveLocation != nullptr;
  };
  auto derives = [](const Shape& shape, const Has&) {
    return shape.numForests == 1 &&
           shape.facts().units != ResponseUnits::none;
  };
  auto takesResponse = [](const Shape&, const Has& has) {
    return has.additiveLocation != nullptr && has.binomialCounts == nullptr;
  };
  auto amplitudes = [](const Shape&, const Has& has) {
    return has.amplitudeCoupling != nullptr;
  };
  auto categories = [](const Shape&, const Has& has) {
    return has.countsCoupling != nullptr;
  };
  constexpr auto accepted = ResponseUpdateResult::accepted;
  return {
    {"setOffset", additive, [&](S& s) {
       return s.setOffset(v.offset.data(), false) == accepted;
     }},
    {"setOffset with its scale", derives, [&](S& s) {
       return s.setOffset(v.offset.data(), true) == accepted;
     }},
    {"setResponse", takesResponse, [&](S& s) {
       return s.setResponse(v.response.data(), false) == accepted;
     }},
    {"setResponse with its scale", derives, [&](S& s) {
       return s.setResponse(v.response.data(), true) == accepted;
     }},
    {"setSurvivalStatus",
     [](const Shape&, const Has& has) { return has.censoring != nullptr; },
     [&](S& s) {
       s.capabilities().censoring->setSurvivalStatus(v.status.data());
       return true;
     }},
    {"setBinomialCounts",
     [](const Shape&, const Has& has) { return has.binomialCounts != nullptr; },
     [&](S& s) {
       return s.capabilities().binomialCounts->setBinomialCounts(
         v.successes.data(), v.trials.data());
     }},
    {"setWeights",
     [](const Shape& shape, const Has&) {
       return shape.facts().weights != WeightsMeaning::none;
     },
     [&](S& s) {
       s.setWeights(v.data.active.data());
       return true;
     }},
    {"setActiveRows", always,
     [&](S& s) { return s.setActiveRows(v.data.active.data()); }},
    {"setActiveRows, then rederiveScale", derives, [&](S& s) {
       return s.setActiveRows(v.data.active.data()) &&
              s.rederiveScale() == accepted;
     }},
    {"a wider setForestBasis", amplitudes,
     [&](S& s) {
       return s.capabilities().amplitudeCoupling->setForestBasis(
         1, v.basis.data(), 3);
     }},
    {"setForestBasisRescaled", amplitudes, [&](S& s) {
       return s.capabilities().amplitudeCoupling->setForestBasisRescaled(
                0, v.basis.data(), 1) == BasisRescaleResult::rescaled;
     }},
    {"setForestWeights", amplitudes,
     [&](S& s) {
       return s.capabilities().amplitudeCoupling->setForestWeights(
         1, v.data.half.data());
     }},
    {"setCounts", categories,
     [&](S& s) {
       return s.capabilities().countsCoupling->setCounts(v.counts.data(),
                                                         v.present.data());
     }},
    {"setCategoryOffset", categories,
     [&](S& s) {
       return s.capabilities().countsCoupling->setCategoryOffset(
         v.categoryOffset.data());
     }}};
}

/// Each of wholeSetters over two chains of every family that takes it, and of
/// a variance forest and the other leaves, after sweeps. A setter that
/// allocates nothing has nothing to fail; its family's line names it.
void runSetterArms(const MissingData& data) {
  constexpr std::size_t n = MissingData::n, p = MissingData::p;
  HarnessRngs rngs;
  auto walk = [&](const std::string& name, const std::vector<double>& response,
                  auto&& make) {
    const SetterValues values(data, response);
    SamplerStateData start;
    auto swept = make();
    Results none;
    swept->run(5, 1, none);
    swept->getState(start);
    std::string silent;
    for (const WholeSetter& setter : wholeSetters(values)) {
      if (!setter.takenBy(swept->shape(), swept->capabilities())) continue;
      auto sampler = make();
      sampler->setState(start, nullptr);
      bool taken = false;
      long allocations =
        countAllocations([&]() { taken = setter.call(*sampler); });
      check(taken, (std::string(setter.name) + ", " + name +
                    ": the sampler takes the call").c_str());
      if (allocations == 0)
        silent += std::string(silent.empty() ? "" : "; ") + setter.name;
      else
        checkFailuresLeaveTheTwin(
          make, start, [&](SamplerBase& s) { (void) setter.call(s); },
          std::string(setter.name) + ", " + name);
    }
    // what a caller that keeps its own copy of the weights relies on: once an
    // array is in, a copy of it goes in with nothing left to fail
    if (swept->shape().facts().weights != WeightsMeaning::none) {
      const std::vector<double> copy(data.active);
      swept->setWeights(data.active.data());
      check(countAllocations([&]() { swept->setWeights(copy.data()); }) == 0,
            (name + ": weights in force, from another array, allocate nothing")
              .c_str());
    }
    printf("ok: %s, setters that allocate nothing: %s\n", name.c_str(),
           silent.empty() ? "none" : silent.c_str());
  };

  std::vector<double> binary(n), grades(n), trials(n, 3.0), successes(n),
    events(n);
  for (std::size_t i = 0; i < n; ++i) {
    binary[i] = data.y[i] > 3.0;
    grades[i] = 1.0 + static_cast<double>(i % 3);
    successes[i] = static_cast<double>(i % 4);
    events[i] = i % 4 != 0;
  }
  using C = ConstantGaussianLeaf;
  auto family = [&]<typename L = C>(
                  const std::string& name, ResponseFamily responseFamily,
                  const std::vector<double>& y, auto&& set,
                  std::type_identity<L> = {}) {
    SamplerOptions options = data.options();
    options.numTrees = 4;
    set(options);
    walk(name, y, [&]() {
      return std::make_unique<Sampler<L>>(
        data.x.data(), y.data(), n, p, nullptr, nullptr, responseFamily, 1.0,
        3.0, 0.378, options, rngs.next(20261230u, 2));
    });
  };
  auto plain = [](SamplerOptions&) {};
  family("gaussian", ResponseFamily::gaussian, data.y, plain);
  family("student-t", ResponseFamily::gaussian, data.y,
         [](SamplerOptions& o) { o.residualDf = 5.0; });
  family("probit", ResponseFamily::probit, binary, plain);
  family("logistic", ResponseFamily::logistic, binary, plain);
  family("binomial", ResponseFamily::logistic, successes,
         [&](SamplerOptions& o) { o.trials = trials.data(); });
  family("aft", ResponseFamily::aft, data.y,
         [&](SamplerOptions& o) { o.survivalStatus = events.data(); });
  family("ordinal", ResponseFamily::ordinal, grades,
         [](SamplerOptions& o) { o.numCategories = 3; });
  family("nbinom", ResponseFamily::nbinom, data.counts, plain);
  family("a variance forest", ResponseFamily::gaussian, data.y,
         [](SamplerOptions& o) { o.numVarianceTrees = 3; });
  const std::size_t covariate[] = {0};
  family("a linear leaf", ResponseFamily::gaussian, data.y,
         [&](SamplerOptions& o) {
           o.leafCovariateColumns = covariate;
           o.numLeafCovariates = 1;
         }, std::type_identity<LinearGaussianLeaf>());
  const std::int8_t directions[p] = {1, 0, 0, 0};
  family("a monotone leaf", ResponseFamily::gaussian, data.y,
         [&](SamplerOptions& o) {
           o = birthsAndDeaths(o);
           o.monotoneDirections = directions;
         }, std::type_identity<MonotoneConstantGaussianLeaf>());

  std::vector<double> levels(2 * n);
  for (std::size_t i = 0; i < n; ++i)
    levels[2 * i + (data.z[i] > 0.0 ? 1 : 0)] = 1.0;
  AmplitudeSpec spec;
  spec.forests.resize(2);
  spec.forests[0].forest.numTrees = 4;
  spec.forests[0].kind = ForestKind::numeric;
  spec.forests[0].basis = data.half.data();
  spec.forests[1].forest.numTrees = 3;
  spec.forests[1].kind = ForestKind::levels;
  spec.forests[1].basis = levels.data();
  spec.forests[1].numBasisColumns = 2;
  const SamplerOptions options = data.options();
  walk("two forests", data.y, [&]() {
    return std::make_unique<Sampler<C>>(
      data.x.data(), data.y.data(), n, p, nullptr, nullptr, 1.0, 3.0, 0.378,
      options, spec, rngs.next(20261231u, 2));
  });

  constexpr std::size_t K = SetterValues::K;
  std::vector<int> counts(n * K, 0);
  std::vector<double> ones(n, 1.0);
  for (std::size_t i = 0; i < n; ++i) counts[(i * 7 % K) * n + i] = 1;
  MultinomialSpec categories;
  categories.numCategories = K;
  categories.counts = counts.data();
  categories.trials = ones.data();
  categories.forest.numTrees = 3;
  walk("multinomial", ones, [&]() {
    return std::make_unique<Sampler<C>>(data.x.data(), n, p, options,
                                        categories, rngs.next(20270101u, 2));
  });
}

/// A full ring of kept draws: a sweep that fails part way drops the slot it
/// began, and the store serves the others, oldest first, as run 1 wrote
/// them, in a state a new sampler takes, as a copy does.
void runSavedRingArm(const HarnessData& data) {
  const std::size_t capacity = 6;
  SamplerOptions options;
  options.keepTrees = true;
  options.numSamplesToStore = capacity;
  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<ext_rng*> rngs;
  auto make = [&]() {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20261106u);
    rngs.push_back(rng);
    return makeHarnessSampler<ConstantGaussianLeaf>(data, options,
                                                    &rngs.back());
  };
  auto served = [](S& sampler) {
    std::vector<std::vector<std::vector<FlatNode>>> draws;
    for (std::size_t d = 0; d < sampler.filledSavedDraws(); ++d) {
      std::size_t slot = sampler.savedSlotForDraw(d);
      std::vector<std::vector<FlatNode>> trees;
      for (std::size_t t = 0; t < sampler.chain(0).numTrees(); ++t)
        trees.push_back(sampler.savedTree(0, slot, t));
      draws.push_back(trees);
    }
    return draws;
  };
  auto sameNode = [](const FlatNode& a, const FlatNode& b) {
    return a.variable == b.variable && a.numMaskWords == b.numMaskWords &&
           a.mask == b.mask && a.flags == b.flags;
  };
  auto sameDraw = [&](const std::vector<std::vector<FlatNode>>& a,
                      const std::vector<std::vector<FlatNode>>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t t = 0; t < a.size(); ++t) {
      if (a[t].size() != b[t].size()) return false;
      for (std::size_t i = 0; i < a[t].size(); ++i)
        if (!sameNode(a[t][i], b[t][i])) return false;
    }
    return true;
  };
  Results none;
  SamplerStateData full;
  std::vector<std::vector<std::vector<FlatNode>>> before;
  {
    auto sampler = make();
    sampler->run(20, capacity, none);
    sampler->getState(full);
    before = served(*sampler);
  }
  check(before.size() == capacity,
        "allocation failure, kept draws: the ring is full");
  long allocations;
  {
    auto sampler = make();
    sampler->setState(full, nullptr);
    allocations = countAllocations([&]() { sampler->run(0, 1, none); });
  }
  long failed = 0, kept = 0, dropped = 0, copied = 0;
  bool otherException = false;
  for (long n = 1; n <= allocations; ++n) {
    auto sampler = make();
    sampler->setState(full, nullptr);
    bool reached = false;
    if (!failsAt(n, [&]() { sampler->run(0, 1, none); }, otherException,
                 reached))
      continue;
    ++failed;
    auto after = served(*sampler);
    bool tail = after.size() <= capacity;
    for (std::size_t d = 0; d < after.size() && tail; ++d)
      tail = sameDraw(after[d], before[before.size() - after.size() + d]);
    if (tail) ++kept;
    if (after.size() < capacity) ++dropped;
    SamplerStateData left;
    sampler->getState(left);
    if (make()->setState(left, nullptr)) ++copied;
  }
  check(failed > 0 && dropped > 0 && !otherException,
        "allocation failure, kept draws: failures reach the caller, some "
        "inside the kept sweep");
  check(kept == failed,
        "allocation failure, kept draws: the store serves run 1's newest "
        "draws the stopped sweep did not touch, oldest first");
  check(copied == failed,
        "allocation failure, kept draws: a new sampler takes the state each "
        "failure leaves");
  printf("ok: allocation failure with kept draws (%ld allocations, %ld "
         "failures, %ld inside the kept sweep)\n", allocations, failed,
         dropped);
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// The sentence an allocation failure reads as where a monotone tree's leaf
/// order is built and counted: a move's preparation and count, wrapped
/// together, and the exact prior draw of the leaf values under either prior,
/// each failed at every allocation it makes, on a fresh leaf each time, as
/// the order and the count keep the capacity of their scratch. Every failure
/// must reach the caller as the site's CountOutOfMemory.
void runMonotoneMessageArm(const HarnessData& data) {
  const std::int8_t directions[] = {1, 0};
  SamplerOptions options = birthsAndDeaths(SamplerOptions());
  options.monotoneDirections = directions;
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  std::unique_ptr<Sampler<MonotoneConstantGaussianLeaf>> sampler;

  // a tree whose last split is on the constrained column, so the move pair
  // shares a component the count orders
  const Tree* tree = nullptr;
  std::int32_t parent = -1;
  const bool found = someSeedServes(20261210u, [&](std::uint32_t from) {
    ext_rng_setSeed(rng, from);
    sampler =
      makeHarnessSampler<MonotoneConstantGaussianLeaf>(data, options, &rng);
    Results none;
    sampler->run(20, 0, none);
    std::vector<std::int32_t> internal;
    for (std::size_t t = 0; t < sampler->chain(0).numTrees(); ++t) {
      const Tree& candidate = sampler->chain(0).tree(t);
      internal.clear();
      candidate.fillNotBottom(0, internal);
      for (std::int32_t node : internal)
        if (candidate.childrenAreBottom(node) &&
            candidate.at(node).rule.variableIndex == 0) {
          tree = &candidate;
          parent = node;
          return true;
        }
    }
    return false;
  });
  check(found, "monotone out-of-memory sentence: a tree with a constrained "
               "split above two leaves");
  if (!found) {
    ext_rng_destroy(rng);
    return;
  }

  auto freshLeaf = [&](MonotonePrior prior) {
    MonotoneConstantGaussianLeaf leaf;
    leaf.scale = 1.0;
    leaf.data = &sampler->data();
    leaf.directions.assign(directions, directions + HarnessData::p);
    leaf.prior = prior;
    return leaf;
  };
  // every allocation of body, failed in turn, reaches the caller as an
  // allocation failure whose what() is expected
  auto everyFailureReads = [](auto&& makeLeaf, auto&& body,
                              const char* expected, const std::string& name) {
    long allocations = 0;
    {
      auto leaf = makeLeaf();
      allocations = countAllocations([&]() { body(leaf); });
    }
    long failed = 0, worded = 0;
    bool otherException = false;
    for (long n = 1; n <= allocations; ++n) {
      auto leaf = makeLeaf();
      bool reached = false;
      std::string message;
      if (!failsAt(n, [&]() { body(leaf); }, otherException, reached,
                   &message))
        continue;
      ++failed;
      worded += message == expected;
    }
    check(allocations > 0 && failed == allocations && !otherException,
          (name + ": every allocation's failure reaches the caller").c_str());
    check(worded == failed,
          (name + ": every failure reads as the site's sentence").c_str());
    printf("ok: %s (%ld allocations, each failure the site's sentence)\n",
           name.c_str(), allocations);
  };

  const CountOutOfMemory moveFailure(CountOutOfMemory::Site::move);
  everyFailureReads(
    [&]() { return freshLeaf(MonotonePrior::leaf); },
    [&](MonotoneConstantGaussianLeaf& leaf) {
      leaf.prepareLogNormalizerRatio(*tree, parent);
      (void) leaf.logNormalizerRatio();
    },
    moveFailure.what(),
    "monotone out-of-memory sentence, a move's order and count");

  const CountOutOfMemory drawFailure(CountOutOfMemory::Site::priorDraw);
  // each site's own sentence, read off the type: the move's names the
  // move's prior, the draw's the draw from the prior
  const std::string moveText(moveFailure.what()), drawText(drawFailure.what());
  check(moveText != drawText &&
          moveText.find("under prior = \"leaf\"") != std::string::npos &&
          drawText.find("to draw its leaf values from the prior") !=
            std::string::npos,
        "monotone out-of-memory sentence: the move and the prior draw each "
        "read as their own site");
  std::vector<double> mu(tree->nodes.size(), 0.0);
  for (MonotonePrior prior : {MonotonePrior::leaf, MonotonePrior::joint})
    everyFailureReads(
      [&]() { return freshLeaf(prior); },
      [&](MonotoneConstantGaussianLeaf& leaf) {
        leaf.drawFromPriorForTree(rng, *tree, 2.0, mu.data());
      },
      drawFailure.what(),
      std::string("monotone out-of-memory sentence, the prior leaf draw "
                  "under prior = ") +
        (prior == MonotonePrior::leaf ? "\"leaf\"" : "\"joint\""));
  ext_rng_destroy(rng);
}

/// The shared level move's calls through a registered view: the allocations
/// each makes, how many drew, and whether the second drew.
struct LevelShiftTally {
  long allocations = 0, calls = 0, drawn = 0;
  bool secondDrew = false;
  int failures = 0;
};

int countLevelShiftAllocations(void* context, dbarts_chain_view* view,
                               std::size_t, int) {
  LevelShiftTally& tally = *static_cast<LevelShiftTally*>(context);
  double S = 0.0;
  int status = DBARTS_OK;
  tally.allocations += countAllocations([&]() {
    status = view->drawSharedLevelShift(view, 1.0, 0.0, &S);
  });
  if (status != DBARTS_OK) ++tally.failures;
  ++tally.calls;
  tally.drawn += S != 0.0;
  if (tally.calls == 2) tally.secondDrew = S != 0.0;
  return 0;
}

/// The shared level move allocates nothing: its buffers are sized before
/// the first hook call (the run's warm pass, each tree's move scratch, the
/// sweep's own monotone leaf draw). Over a hooked run of 200 sweeps, on a
/// constant and a monotone forest: from a fresh sampler, of one chain and of
/// two on one thread, so the warm pass readies every chain; after a state
/// install, whose trees no sweep of this sampler has met; and after a draw of
/// every tree from the prior under a mixture that freezes the structure, so
/// every tree sits out the first call and is eligible at the second, with no
/// sweep to have grown a structure since. On a logistic response too, whose
/// offset write rebuilds the working response in place.
template <typename L>
void runLevelShiftArm(const HarnessData& data, SamplerOptions options,
                      const std::string& leaf,
                      ResponseFamily family = ResponseFamily::gaussian) {
  using S = Sampler<L>;
  std::vector<ext_rng*> rngs;
  // one generator per chain, seeds from seed up
  auto make = [&](SamplerOptions o, std::uint32_t seed) {
    std::size_t first = rngs.size();
    for (std::size_t c = 0; c < o.numChains; ++c) {
      ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
      ext_rng_setSeed(rng, seed + static_cast<std::uint32_t>(c));
      rngs.push_back(rng);
    }
    return makeHarnessSampler<L>(data, o, rngs.data() + first, family);
  };
  auto hookedRun = [&](S& sampler) {
    LevelShiftTally tally;
    std::size_t numChains = sampler.numChains();
    bartcore_bridge::ShippedSweepHook hook;
    hook.set(&countLevelShiftAllocations, &tally, numChains, HarnessData::n);
    SweepHook engine = hook.prepareRun(numChains, HarnessData::n, false);
    Results none;
    sampler.run(100, 100, none, {}, engine);
    return tally;
  };
  auto report = [&](const LevelShiftTally& tally, const char* when,
                    long numChains = 1) {
    std::string name = "shared level move, " + leaf + " leaf, " + when;
    check(tally.calls == 200 * numChains && tally.failures == 0 &&
            tally.drawn > 0,
          (name + ": every call answers, and some draw").c_str());
    check(tally.allocations == 0,
          (name + ": no call allocates").c_str());
    printf("ok: %s (%ld calls, %ld drew, %ld allocations)\n", name.c_str(),
           tally.calls, tally.drawn, tally.allocations);
  };
  Results none;
  {
    auto sampler = make(options, 20261211u);
    report(hookedRun(*sampler), "from a fresh sampler");
  }
  {
    SamplerOptions two = options;
    two.numChains = 2;
    two.numThreads = 1;
    auto sampler = make(two, 20261215u);
    report(hookedRun(*sampler), "from a fresh sampler of two chains", 2);
  }
  {
    SamplerStateData grown;
    {
      auto source = make(options, 20261212u);
      source->run(60, 0, none);
      source->getState(grown);
    }
    auto sampler = make(options, 20261213u);
    check(sampler->setState(grown, nullptr),
          ("shared level move, " + leaf + " leaf: the state installs").c_str());
    report(hookedRun(*sampler), "after a state install");
  }
  {
    SamplerOptions frozen = options;
    frozen.birthOrDeathProbability = 0.0;
    frozen.changeProbability = 0.0;
    frozen.swapProbability = 0.0;
    frozen.perturbProbability = 0.0;
    frozen.ruleGibbsProbability = 0.0;
    auto sampler = make(frozen, 20261214u);
    sampler->run(5, 0, none);
    sampler->sampleTreesFromPrior();
    LevelShiftTally tally = hookedRun(*sampler);
    check(tally.secondDrew,
          ("shared level move, " + leaf + " leaf, after a prior draw under "
           "a frozen structure: the trees are eligible at the second call")
            .c_str());
    report(tally, "after a prior draw under a frozen structure");
  }
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// Every factory's creation, from sparse predictors and under a mask, with each
/// of its allocations failing: a bad_alloc, no sampler and no block left.
void runCreationArm() {
  const CreationFixture fixture;
  std::vector<double> mask(CreationFixture::n, 1.0);
  for (std::size_t i = 3; i < mask.size(); i += 7) mask[i] = 0.0;
  SamplerOptions options;
  options.numTrees = 3;
  options.numChains = 2;
  options.keepTrees = true;
  options.predictors = fixture.sparseSource();
  options.activeRows = mask.data();
  ext_rng* rngs[2];
  for (ext_rng*& rng : rngs)
    rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  for (CreationRoute route : creationRoutes) {
    const long before = liveBlocks.load();
    bool otherException = false, reached = true, made = false, whole = true;
    long failed = 0, absorbed = 0;
    for (long k = 1; reached && k < 4000; ++k) {
      std::unique_ptr<SamplerBase> sampler;
      bool threw = failsAt(
        k, [&] { sampler = fixture.create(route, nullptr, options, rngs); },
        otherException, reached);
      if (threw) ++failed;
      else if (reached) ++absorbed;
      else made = sampler != nullptr;
      sampler.reset();
      whole = whole && liveBlocks.load() == before;
    }
    std::string name = nameOf(route);
    check(made && failed > 0 && absorbed == 0 && !otherException,
          (name + ": a creation short of memory is a bad_alloc").c_str());
    check(whole, (name + ": and leaves no block").c_str());
    printf("  creation, %s: %ld allocations failed\n", name.c_str(), failed);
  }
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  printf("ok: a creation short of memory leaves nothing\n");
}

/// Calls \p entry with its first allocation failing, then its second, and on
/// until it makes no more, each time after \p prepare. No exception may leave
/// it: it succeeds without what it could not allocate, or reports
/// DBARTS_OUT_OF_MEMORY with no message, the one an earlier failure left
/// included.
template <typename Prepare, typename Entry>
void failEachAllocation(const std::string& name, Prepare&& prepare,
                        Entry&& entry) {
  bool otherException = false, reached = true, threw = false, told = true;
  long failures = 0;
  for (long n = 1; reached && n < 4000; ++n) {
    prepare();
    // leaves a message on this thread
    dbarts_sampler_spec_init(nullptr, 0);
    dbarts_status status = DBARTS_OK;
    threw = failsAt(
              n, [&] { status = entry(); }, otherException, reached) ||
            threw;
    if (status >= 0) continue;
    ++failures;
    if (status != DBARTS_OUT_OF_MEMORY || *dbarts_lastErrorMessage() != '\0') {
      told = false;
      printf("  %s, allocation %ld: status %d, message '%s'\n", name.c_str(),
             n, status, dbarts_lastErrorMessage());
    }
  }
  check(!threw && !otherException && !reached,
        ("flat entries: no exception leaves " + name).c_str());
  check(told, ("flat entries: " + name + " reports it is out of memory").c_str());
  printf("  %s: %ld failing allocations reported\n", name.c_str(), failures);
}

int doNothing(void*, dbarts_chain_view*, std::size_t, int) { return 0; }

// Every entry that allocates, with each of its allocations failing: a status
// rather than an exception, a creation that leaves NULL and no block behind it,
// and a sampler that is freed whole.
void runFlatEntriesArm() {
  constexpr std::size_t n = 40, p = 2, draws = 3, chains = 2;
  std::vector<double> x(n * p), y(n), codes(n), others(n), events(n);
  std::vector<double> distinct(n);
  std::vector<double> fits(n * draws * chains);
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = static_cast<double>((7 * i) % n);
    x[i + n] = static_cast<double>((11 * i) % n);
    y[i] = 0.1 * x[i] + std::sin(static_cast<double>(i));
    codes[i] = static_cast<double>(i % 3);
    others[i] = static_cast<double>((i / 3) % 3);
    distinct[i] = static_cast<double>(3 * i + 5);
    events[i] = i % 4 != 0;
  }
  const dbarts_predictor_source source =
    dbarts_dense_predictor_source(x.data(), n, p);
  // fewer test rows than training ones, and an offset of just as many values,
  // so that a sanitizer sees a set that reads past them
  const std::vector<double> testOffset(7, 0.25);
  const dbarts_predictor_source testSource =
    dbarts_dense_predictor_source(x.data(), testOffset.size(), p);
  dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;
  spec.x = &source;
  spec.xTest = &testSource;
  spec.y = y.data();
  spec.sigmaEstimate = 1.0;
  spec.numTrees = 5;
  spec.numChains = chains;
  spec.numThreads = 2;
  spec.hasSeed = 1;
  spec.seed = 3;
  spec.keepTrees = 1;
  spec.numSamplesToStore = draws;

  dbarts_sampler* sampler = nullptr;
  auto keep = [] {};
  auto renew = [&] {
    dbarts_sampler_destroy(sampler);
    check(dbarts_sampler_create(&spec, &sampler) == DBARTS_OK,
          "flat entries: a sampler to fail in");
  };
  // what is allocated once and kept, a thread's error record say
  renew();
  dbarts_sampler_run(sampler, 1, 1, nullptr);
  dbarts_sampler_destroy(sampler);
  sampler = nullptr;

  const long before = liveBlocks.load();
  bool leftNull = true;
  failEachAllocation("dbarts_sampler_create", keep, [&] {
    dbarts_sampler* created = nullptr;
    const dbarts_status status = dbarts_sampler_create(&spec, &created);
    if (status != DBARTS_OK) leftNull = leftNull && created == nullptr;
    dbarts_sampler_destroy(created);
    return status;
  });
  check(leftNull, "flat entries: a failed creation leaves NULL");
  check(liveBlocks.load() == before,
        "flat entries: a failed creation and a destroyed sampler leave no "
        "block");

  failEachAllocation("dbarts_sampler_run", renew, [&] {
    return dbarts_sampler_run(sampler, 1, 2, nullptr);
  });
  check(dbarts_sampler_run(sampler, 0, draws, nullptr) == DBARTS_OK,
        "flat entries: draws to predict from");
  failEachAllocation("dbarts_sampler_predict", keep, [&] {
    return dbarts_sampler_predict(sampler, &source, nullptr, 2, fits.data());
  });
  failEachAllocation("dbarts_sampler_setResponse", keep, [&] {
    return dbarts_sampler_setResponse(sampler, y.data(), 1);
  });
  failEachAllocation("dbarts_sampler_setOffset", keep, [&] {
    return dbarts_sampler_setOffset(sampler, y.data(), 1);
  });
  failEachAllocation("dbarts_sampler_setTestOffset", keep, [&] {
    return dbarts_sampler_setTestOffset(sampler, testOffset.data());
  });
  failEachAllocation("dbarts_sampler_setSweepHook", keep, [&] {
    return dbarts_sampler_setSweepHook(sampler, &doNothing, nullptr);
  });
  auto keepThree = [&] { dbarts_sampler_setTreeStorage(sampler, 1, draws); };
  failEachAllocation("dbarts_sampler_setTreeStorage", keepThree, [&] {
    return dbarts_sampler_setTreeStorage(sampler, 1, draws + 1);
  });
  failEachAllocation("dbarts_sampler_sampleTreesFromPrior", renew, [&] {
    return dbarts_sampler_sampleTreesFromPrior(sampler);
  });
  failEachAllocation("dbarts_sampler_getInfo", keep, [&] {
    dbarts_forest_info forest = DBARTS_FOREST_INFO_INIT;
    dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
    info.forests = &forest;
    info.forestsLength = 1;
    return dbarts_sampler_getInfo(sampler, &info);
  });
  failEachAllocation("dbarts_sampler_getSigmas", keep, [&] {
    return dbarts_sampler_getSigmas(sampler, fits.data());
  });

  // an ordinal response is filed by category in the room creation took
  spec.y = codes.data();
  spec.family = DBARTS_FAMILY_ORDINAL;
  spec.numCategories = 3;
  renew();
  auto setCodes = [&](dbarts_sampler* s) {
    return dbarts_sampler_setResponse(s, others.data(), 1);
  };
  check(countAllocations([&] { setCodes(sampler); }) == 0,
        "flat entries: an ordinal response set allocates nothing");
  {
    // so are rows out by weight at creation, or at new data, that come in later
    const double categories[] = {1.0, 2.0, 3.0, 2.0};
    const double none[] = {0.0, 0.0, 0.0, 0.0}, all[] = {1.0, 1.0, 1.0, 1.0};
    double unused = 1.0;
    bartcore::OrdinalResponse response(categories, nullptr, 2, 3, none);
    const long created = countAllocations([&] { response.setWeights(all); });
    response.setData(categories, nullptr, none, nullptr, nullptr, 4, &unused);
    const long renewed = countAllocations([&] { response.setWeights(all); });
    check(
      created == 0 && renewed == 0,
      "an ordinal response has room for the rows its weights leave out"
    );
  }
  spec.family = DBARTS_FAMILY_NBINOM;
  renew();
  check(countAllocations([&] {
          dbarts_sampler_setResponse(sampler, distinct.data(), 1);
        }) == 0,
        "flat entries: a count response set allocates nothing where the shape "
        "is drawn, every count another");
  {
    // so does one that new data gave more rows, all of count 0, which the tally
    // of the distinct positive counts passes over: its room is by the rows
    const double few[] = {1.0, 1.0}, zeros[] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const double each[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double unused = 1.0;
    bartcore::NBResponse response(few, nullptr, 2, 0.0);
    response.setData(zeros, nullptr, nullptr, nullptr, nullptr, 6, &unused);
    check(countAllocations([&] {
            response.setResponse(each, true, &unused);
          }) == 0,
          "a count response has room for every row's own count after a set of "
          "more rows");
  }
  spec.family = DBARTS_FAMILY_AFT;
  spec.y = y.data();
  spec.survivalStatus = events.data();
  renew();
  dbarts_status offsetSet = DBARTS_UNSUPPORTED;
  check(countAllocations([&] {
          offsetSet = dbarts_sampler_setOffset(sampler, x.data(), 1);
        }) == 0 && offsetSet == DBARTS_OK,
        "flat entries: an aft offset set with its scale allocates nothing");

  // the warning after a run whose k has no finite value
  spec.y = y.data();
  spec.family = DBARTS_FAMILY_GAUSSIAN;
  spec.kIsDrawn = 1;
  spec.kPriorScale = HUGE_VAL;
  spec.k = 1e300;
  spec.nodeScale = 1e-30;
  spec.keepTrees = 0;
  failEachAllocation("dbarts_sampler_run, k diverging", renew, [&] {
    return dbarts_sampler_run(sampler, 0, 1, nullptr);
  });
  dbarts_sampler_destroy(sampler);
  check(liveBlocks.load() == before,
        "flat entries: every sampler is given back whole");
  printf("ok: no exception leaves a flat entry whose allocation fails\n");
}

/// How many maps of the training rows take four bytes a leaf.
template <typename S>
std::size_t numWideMaps(S& sampler) {
  std::size_t numWide = 0;
  for (std::size_t c = 0; c < sampler.numChains(); ++c)
    for (std::size_t f = 0; f < sampler.chain(c).numForests(); ++f)
      numWide += TestPeer::leafMapIsWide(
        *TestPeer::forestLeafOf(sampler.chain(c), f, 0).map) ? 1 : 0;
  return numWide;
}

/// A state's install refused as it widens each of a sampler's \p numMaps leaf
/// maps in turn: \p started's sampler, whose maps are bytes, given \p grown
/// stays bit for bit one never given it.
template <typename Started>
void checkRefusedInstallsLeaveTheTwin(Started&& started,
                                      const SamplerStateData& grown,
                                      std::size_t numMaps,
                                      const std::string& name) {
  const Twin twin(*started());
  std::vector<long> refused(numMaps, 0);
  long failed = 0, twins = 0;
  bool otherException = false, reached = true;
  for (long n = 1; reached; ++n) {
    auto sampler = started();
    if (!failsAt(n, [&]() { sampler->setState(grown, nullptr); },
                 otherException, reached))
      continue;
    const std::size_t numWide = numWideMaps(*sampler);
    if (numWide >= numMaps) continue;
    ++refused[numWide];
    ++failed;
    twins += isTheTwin(*sampler, twin) ? 1 : 0;
  }
  check(!otherException &&
          std::find(refused.begin(), refused.end(), 0) == refused.end(),
        (name + ": a state install is refused at each map").c_str());
  check(twins == failed,
        (name + ": a state install refused there leaves the sampler bit for "
                "bit one never given it").c_str());
}

/// The widening of a leaf map refused, on two chains whose maps take four bytes
/// from a tree's first split, over the steps that can split a single leaf: a
/// move leaves its tree as the sweep before did, a state's install and a warm
/// start leave the sampler as it was, and the other steps leave it whole.
template <typename L>
void runWideningArms(const HarnessData& data, SamplerOptions options,
                     const std::string& leaf, std::uint32_t seed) {
  options.numChains = 2;
  std::vector<ext_rng*> rngs;
  const auto make = [&]() {
    for (std::uint32_t c = 0; c < 2; ++c) {
      rngs.push_back(ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL));
      ext_rng_setSeed(rngs.back(), seed + c);
    }
    auto sampler =
      makeHarnessSampler<L>(data, options, rngs.data() + rngs.size() - 2);
    for (std::size_t c = 0; c < 2; ++c)
      TestPeer::setMaxByteNodes(sampler->chain(c), 2);
    return sampler;
  };
  Results none;
  SamplerStateData stumps, grown;
  std::vector<SamplerStateData> sweeps(4);
  {
    auto sampler = make();
    sampler->getState(stumps);
    sweeps[0] = stumps;
    for (std::size_t k = 1; k < sweeps.size(); ++k) {
      sampler->run(0, 1, none);
      sampler->getState(sweeps[k]);
    }
    sampler->run(0, 5, none);
    sampler->getState(grown);
  }
  const auto widens = [&](auto&& step, const std::string& name) {
    auto sampler = make();
    sampler->setState(stumps, nullptr);
    const std::size_t before = numWideMaps(*sampler);
    step(*sampler);
    check(before == 0 && numWideMaps(*sampler) == 2,
          (name + ": the step widens both chains' maps").c_str());
  };
  const auto refuse = [&](auto&& step, const std::string& what,
                          const std::vector<SamplerStateData>* kept = nullptr) {
    const std::string name =
      "allocation failure as leaf maps widen, " + leaf + " leaf, " + what;
    widens(step, name);
    report(failEachAllocation(make, stumps, step, RowsIn::newSampler, nullptr,
                              kept),
           name);
  };
  refuse(
    [&](Sampler<L>& s) {
      for (int k = 0; k < 3; ++k) s.run(0, 1, none);
    },
    "sweeps", &sweeps);
  refuse(sweepTestRows<Sampler<L>>, "sweeps that fit test rows");
  refuse([](Sampler<L>& s) { s.sampleTreesFromPrior(); }, "a prior tree draw");
  // the leaves that take covariates grow no tree from its root
  if constexpr (!VectorLeafModel<L>)
    refuse([](Sampler<L>& s) { s.growFromRoot(1); }, "a grow from the root");

  const auto install = [&](Sampler<L>& s) { s.setState(grown, nullptr); };
  refuse(install, "a state install");
  const auto started = [&]() {
    auto sampler = make();
    sampler->setState(stumps, nullptr);
    return sampler;
  };
  const std::string name =
    "allocation failure as leaf maps widen, " + leaf + " leaf";
  checkRefusedInstallsLeaveTheTwin(started, grown, 2, name);
  const std::vector<std::pair<std::size_t, int>> live = {{0, -1}, {1, -1}};
  const auto warmStart = [&](Sampler<L>& s) {
    (void) s.installForests(grown, live, data.x.data());
  };
  refuse(warmStart, "a warm start");
  checkFailuresLeaveTheTwin(started, warmStart, name + ", a warm start");
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
}

/// The same refused install where each of two chains holds two forests, a map
/// each.
void runWideningForestsArm(const HarnessData& data, std::uint32_t seed) {
  using S = Sampler<ConstantGaussianLeaf>;
  std::vector<double> z(HarnessData::n);
  for (std::size_t i = 0; i < z.size(); ++i) z[i] = i % 3 == 0 ? 1.0 : 0.0;
  AmplitudeSpec spec;
  spec.mu.numTrees = 4;
  spec.tau.numTrees = 3;
  spec.z = z.data();
  SamplerOptions options;
  options.numChains = 2;
  HarnessRngs rngs;
  const auto make = [&]() {
    auto sampler = std::make_unique<S>(
      data.x.data(), data.y.data(), HarnessData::n, HarnessData::p, nullptr,
      nullptr, 1.0, 3.0, 0.378, options, spec, rngs.next(seed, 2));
    for (std::size_t c = 0; c < 2; ++c)
      TestPeer::setMaxByteNodes(sampler->chain(c), 2);
    return sampler;
  };
  SamplerStateData stumps, grown;
  {
    Results none;
    auto sampler = make();
    sampler->getState(stumps);
    sampler->run(0, 20, none);
    check(numWideMaps(*sampler) == 4,
          "leaf maps, two forests: the sweeps widen every map");
    sampler->getState(grown);
  }
  checkRefusedInstallsLeaveTheTwin(
    [&]() {
      auto sampler = make();
      sampler->setState(stumps, nullptr);
      return sampler;
    },
    grown, 4, "allocation failure as leaf maps widen, two forests");
}

}  // namespace

void runAllocTests() {
  HarnessData data;
  runLeafArms<ConstantGaussianLeaf>(data, SamplerOptions(), "constant",
                                    20261106u);
  const std::size_t covariates[] = {0};
  SamplerOptions linear;
  linear.leafCovariateColumns = covariates;
  linear.numLeafCovariates = 1;
  runLeafArms<LinearGaussianLeaf>(data, linear, "linear", 20261107u);
  const std::int8_t directions[] = {1, 0};
  SamplerOptions monotone = birthsAndDeaths(SamplerOptions());
  monotone.monotoneDirections = directions;
  runLeafArms<MonotoneConstantGaussianLeaf>(data, monotone, "monotone",
                                            20261109u);
  runOneForestBlockArm<ConstantGaussianLeaf>(data, SamplerOptions(),
                                             "constant", 20261110u);
  runOneForestBlockArm<LinearGaussianLeaf>(data, linear, "linear", 20261111u);
  runOneForestBlockArm<MonotoneConstantGaussianLeaf>(data, monotone, "monotone",
                                                     20261112u);
  runForestsBlockArms(data);
  runVarianceArms(data);
  SamplerOptions sweptMoves;
  sweptMoves.birthOrDeathProbability = 0.4;
  sweptMoves.swapProbability = 0.2;
  sweptMoves.perturbProbability = 0.1;
  sweptMoves.ruleGibbsProbability = 0.1;
  sweptMoves.changeProbability = 0.2;
  runVarianceSweepArms(data, sweptMoves, 8, "variance forest");
  sweptMoves.numChains = 2;
  sweptMoves.numThreads = 2;
  runVarianceSweepArms(data, sweptMoves, 3, "variance forest, two threads");
  runPredictorArms(data, SamplerOptions(), "constant leaf", 20261124u);
  SamplerOptions variance;
  variance.numVarianceTrees = 3;
  runPredictorArms(data, variance, "variance forest", 20261125u);
  // a throw in one chain's rebuild, and in the store before any chain's,
  // with another chain the store has moved under
  SamplerOptions twoChains = variance;
  twoChains.numChains = 2;
  runPredictorArms(data, twoChains, "two chains", 20261126u);
  // missing values and test rows, each tree's map of whose leaves a failure
  // must leave its tree's or marked
  const HarnessData tested = HarnessData::withMissingAndTestRows();
  const std::string testRows = ", with missing values and test rows";
  runLeafArms<ConstantGaussianLeaf>(tested, SamplerOptions(),
                                    "constant" + testRows, 20261226u);
  runLeafArms<LinearGaussianLeaf>(tested, linear, "linear" + testRows,
                                  20261227u);
  runVarianceArms(tested, "variance forest" + testRows);
  runVarianceSweepArms(tested, sweptMoves, 2, "variance forest" + testRows);
  runPredictorArms(tested, twoChains, "two chains" + testRows, 20261229u);
  runWideningArms<ConstantGaussianLeaf>(tested, SamplerOptions(), "constant",
                                        20261230u);
  runWideningArms<MonotoneConstantGaussianLeaf>(tested, monotone, "monotone",
                                                20261231u);
  runWideningArms<LinearGaussianLeaf>(tested, linear, "linear", 20270103u);
  runWideningForestsArm(data, 20270102u);
  runCreationArm();
  runMultinomialTestRowsArm(tested);
  runTestLeafRoomArm(tested);
  runTestRowThreadsArm(tested);
  runChainThreadsArm(tested);
  runMonotoneSettleArm(data);
  runMonotoneMessageArm(data);
  runMaskPoolCompactionArm();
  runPooledFactorArm(0, 20261113u, "constant leaf");
  for (std::uint32_t seed = 20261114u; seed < 20261118u; ++seed)
    runPooledFactorArm(3, seed, "variance forest");
  runMaskPoolBoundArm();
  const MissingData missing;
  runMissingValueArms(missing);
  SamplerOptions kept = missing.options();
  kept.numVarianceTrees = 3;
  runKeptDrawsArm<ConstantGaussianLeaf>(missing, kept, "a constant leaf");
  kept = missing.options();
  kept.leafCovariateColumns = covariates;
  kept.numLeafCovariates = 1;
  runKeptDrawsArm<LinearGaussianLeaf>(missing, kept, "a linear leaf");
  runSparseColumnArm<ConstantGaussianLeaf>(missing, Failing::one,
                                           "constant leaf");
  runSparseColumnArm<LinearGaussianLeaf>(missing, Failing::one, "linear leaf");
  runSparseColumnArm<LinearGaussianLeaf>(
    missing, Failing::everyLater, "linear leaf, every later one failed too");
  runSetterArms(missing);
  runSavedRingArm(data);
  runPredictArm(data);
  runMultinomialSetDataArm(data);
  runFlatEntriesArm();
  runLevelShiftArm<ConstantGaussianLeaf>(data, SamplerOptions(), "constant");
  runLevelShiftArm<MonotoneConstantGaussianLeaf>(data, monotone, "monotone");
  runLevelShiftArm<ConstantGaussianLeaf>(data, SamplerOptions(),
                                         "logistic constant",
                                         ResponseFamily::logistic);
}
