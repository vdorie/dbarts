// The per-row marks (ResponseModel's row marks): a row is marked wherever its
// fit, offset, response, weight, membership or the family's shape moves
// outside a sweep, and cleared only by its own draw in the augmentation
// refresh. Each setter's marked set against the rows it moves; the marks
// inside a sweep hook, through the chain view's offset and the shared level
// move on one chain of a threaded run; a state install, which is how a copy
// is made, marking every row; a canceled refresh leaving the rows it had not
// reached marked, and the estimated-r refresh putting the marks back with the
// latents (the collapsed move's undo is checkCancelPutsBack's, in
// test_ensemble.cpp); and the inventory of the bridge's and the flat C API's
// entries, each either reaching a marking setter or listed with why it moves
// no row's conditional.
//
// Each case owns its generators and draws nothing from the shared runif01
// stream.

#include "common.hpp"

#include <algorithm>
#include <fstream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <string>

#include <dbarts/dbarts.h>

#ifndef DBARTS_SOURCE_ROOT
#  error "the Makefile defines DBARTS_SOURCE_ROOT, the package's source tree"
#endif

namespace {

constexpr std::size_t markN = 40, markP = 2;

/// The rows chain \p c of \p sampler holds marked, in order.
template <typename S>
std::vector<std::size_t> markedRows(const S& sampler, std::size_t c) {
  const std::vector<std::uint8_t>& marks =
    TestPeer::response(sampler.chain(c)).rowMarks();
  std::vector<std::size_t> rows;
  for (std::size_t i = 0; i < marks.size(); ++i)
    if (marks[i] != 0) rows.push_back(i);
  return rows;
}

std::vector<std::size_t> everyRow(std::size_t n) {
  std::vector<std::size_t> rows(n);
  for (std::size_t i = 0; i < n; ++i) rows[i] = i;
  return rows;
}

/// Whether every chain of \p sampler holds exactly \p expected marked.
template <typename S>
bool everyChainMarks(const S& sampler,
                     const std::vector<std::size_t>& expected) {
  bool equal = true;
  for (std::size_t c = 0; c < sampler.numChains(); ++c)
    equal = equal && markedRows(sampler, c) == expected;
  return equal;
}

struct MarkData {
  std::vector<double> x, binary, offset, weights;
  MarkData() : x(markN * markP), binary(markN), offset(markN), weights(markN) {
    for (std::size_t i = 0; i < markN; ++i) {
      x[i] = static_cast<double>((i * 7) % markN) / markN;
      x[markN + i] = static_cast<double>((i * 13) % markN) / markN;
      binary[i] = x[i] + 0.3 * x[markN + i] > 0.6 ? 1.0 : 0.0;
      offset[i] = 0.1 * static_cast<double>(i % 3);
      weights[i] = 1.0 + static_cast<double>(i % 2);
    }
  }
};

/// A logistic sampler of \p numChains chains on \p data at \p weights
/// (null for unit weights), run \p sweeps sweeps, of which one draws every
/// row's latent and leaves no row marked. freshLatentsAfterChange is off, so
/// the sweep after a change draws fresh only the rows it marked.
std::unique_ptr<ConstantLeafSampler> drawnLogistic(const MarkData& data,
                                                   std::size_t numChains,
                                                   std::vector<ext_rng*>& rngs,
                                                   std::uint32_t seed,
                                                   const double* weights =
                                                     nullptr,
                                                   std::size_t sweeps = 1) {
  SamplerOptions options;
  options.numTrees = 5;
  options.numChains = numChains;
  options.freshLatentsAfterChange = false;
  rngs.resize(numChains);
  for (std::size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], seed + static_cast<std::uint32_t>(c));
  }
  auto sampler = std::make_unique<ConstantLeafSampler>(
    data.x.data(), data.binary.data(), markN, markP, weights, nullptr,
    ResponseFamily::logistic, 1.0, 3.0, 1.0, options, rngs.data());
  Results none;
  if (sweeps > 0) sampler->run(sweeps, 0, none);
  return sampler;
}

void destroyRngs(std::vector<ext_rng*>& rngs) {
  for (ext_rng* rng : rngs) ext_rng_destroy(rng);
  rngs.clear();
}

/// The rows whose total in some forest of chain \p c differs, bit for bit,
/// between \p before and the chain now.
template <typename S>
std::vector<std::size_t>
rowsWhoseTotalsMoved(const S& sampler, std::size_t c,
                     const std::vector<std::vector<double>>& before) {
  std::vector<std::size_t> rows;
  for (std::size_t i = 0; i < markN; ++i) {
    bool moved = false;
    for (std::size_t f = 0; f < before.size(); ++f)
      moved = moved ||
              TestPeer::totalFitsInForest(sampler.chain(c), f)[i] !=
                before[f][i];
    if (moved) rows.push_back(i);
  }
  return rows;
}

template <typename S>
std::vector<std::vector<double>> totalsOf(const S& sampler, std::size_t c) {
  std::vector<std::vector<double>> totals;
  for (std::size_t f = 0; f < sampler.chain(c).numForests(); ++f)
    totals.push_back(TestPeer::totalFitsInForest(sampler.chain(c), f));
  return totals;
}

// ---- the setters -----------------------------------------------------------

/// One sweep of \p sampler with the step forced: whether on every chain the
/// rows in the likelihood (\p mask's rows of 1, every row where it is empty)
/// that the sweep found unmarked all stepped and no other row did, with no
/// close call. A marked row in the likelihood is then drawn by the rule
/// without the step, a fresh draw, which its cleared mark shows.
template <typename S>
bool sweepDrawsMarkedFresh(S& sampler, const std::vector<double>& mask) {
  const std::size_t numChains = sampler.numChains();
  std::vector<LatentStepCounts> before(numChains);
  std::vector<std::uint64_t> unmarked(numChains, 0);
  for (std::size_t c = 0; c < numChains; ++c) {
    before[c] = sampler.chain(c).latentStepCounts();
    const std::vector<std::uint8_t>& marks =
      TestPeer::response(sampler.chain(c)).rowMarks();
    for (std::size_t i = 0; i < markN; ++i)
      if ((mask.empty() || mask[i] != 0.0) && marks[i] == 0) ++unmarked[c];
  }
  Results results;
  sampler.run(1, 0, results);
  bool fresh = true;
  for (std::size_t c = 0; c < numChains; ++c) {
    const LatentStepCounts after = sampler.chain(c).latentStepCounts();
    fresh = fresh && after.steps - before[c].steps == unmarked[c] &&
            after.closeCalls == before[c].closeCalls;
  }
  return fresh;
}

/// Creation marks every row and a sweep clears every row it draws. Each
/// setter on a drawn two-chain logistic sampler then marks its set on
/// every chain: every row for an offset, a response, a state, a forced
/// predictor refresh, new cut points, the prior draws and new data; the rows
/// whose weight changes for weights; the rows a mask leaves out; and, for an
/// unforced predictor update, exactly the rows whose fit moved. With the
/// step forced, the sweep after each setter draws the rows it marked fresh
/// and steps every other row in the likelihood. Run at unit weights and at
/// \p base, fractional weights, where only the step reads a row's value.
void testSetterMarks(const std::vector<double>& base) {
  MarkData data;
  const std::vector<std::size_t> all = everyRow(markN), none;
  const double* created = base.empty() ? nullptr : base.data();
  const char* at = base.empty() ? "" : " at fractional weights";
  char label[200];
  std::vector<ext_rng*> rngs;
  {
    SamplerOptions options;
    options.numTrees = 5;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 11u);
    ConstantLeafSampler fresh(data.x.data(), data.binary.data(), markN, markP,
                              created, nullptr, ResponseFamily::logistic, 1.0,
                              3.0, 1.0, options, &rng);
    std::snprintf(label, sizeof label, "marks: creation marks every row%s",
                  at);
    check(everyChainMarks(fresh, all), label);
    ext_rng_destroy(rng);
  }
  auto sampler = drawnLogistic(data, 2, rngs, 21u, created);
  sampler->setLatentMethod(LatentMethod::step);
  std::snprintf(label, sizeof label,
                "marks: a sweep clears every row it draws%s", at);
  check(everyChainMarks(*sampler, none), label);

  // each setter runs on a sampler whose rows are all drawn, and the sweep
  // after it draws the rows it marked
  std::vector<double> mask;  // the rows in the likelihood, empty for all
  auto marksAfter = [&](const char* what, auto&& set,
                        const std::vector<std::size_t>& expected) {
    bool cleared = everyChainMarks(*sampler, none);
    set();
    std::snprintf(label, sizeof label, "marks: %s marks %s on every chain%s",
                  what, expected.size() == markN ? "every row" : "its rows",
                  at);
    check(cleared && everyChainMarks(*sampler, expected), label);
    std::snprintf(label, sizeof label,
                  "marks: the sweep after %s draws its marked rows fresh and "
                  "steps the rest%s",
                  what, at);
    check(sweepDrawsMarkedFresh(*sampler, mask), label);
  };

  marksAfter("setOffset",
             [&] { sampler->setOffset(data.offset.data(), false); }, all);
  std::vector<double> flipped(data.binary);
  flipped[3] = 1.0 - flipped[3];
  marksAfter("setResponse",
             [&] { sampler->setResponse(flipped.data(), false); }, all);
  // weights mark the rows whose weight changed, told from the sampler's own
  // copy where the new values arrive in the buffer the old ones were read
  // from: one more at the odd rows, then two more at row 4 in place, then
  // back to the creation's
  std::vector<double> buffer(markN);
  for (std::size_t i = 0; i < markN; ++i)
    buffer[i] = (base.empty() ? 1.0 : base[i]) + static_cast<double>(i % 2);
  std::vector<std::size_t> odd;
  for (std::size_t i = 1; i < markN; i += 2) odd.push_back(i);
  marksAfter("setWeights", [&] { sampler->setWeights(buffer.data()); }, odd);
  marksAfter("setWeights in place", [&] {
    buffer[4] += 2.0;
    sampler->setWeights(buffer.data());
  }, {4});
  std::vector<std::size_t> notBase(odd);
  notBase.insert(notBase.begin() + 2, 4);  // 1, 3, 4, 5, 7, ...
  marksAfter("setWeights back", [&] { sampler->setWeights(created); },
             notBase);

  // a mask marks the rows it changes and no other; a row out of the
  // likelihood is not drawn, so it stays marked through the sweep
  std::vector<double> maskA(markN, 1.0), maskB(markN, 1.0);
  maskA[3] = maskA[7] = 0.0;
  maskB[7] = maskB[9] = 0.0;
  marksAfter("setActiveRows", [&] {
    check(sampler->setActiveRows(maskA.data()), "mask in");
    mask = maskA;
  }, {3, 7});
  bool outKept = everyChainMarks(*sampler, {3, 7});
  check(sampler->setActiveRows(maskB.data()), "mask moved");
  mask = maskB;
  std::snprintf(label, sizeof label,
                "marks: a row out of the likelihood stays marked, and a moved "
                "mask marks the rows it changes%s",
                at);
  check(outKept && everyChainMarks(*sampler, {3, 7, 9}), label);
  bool freshB = sweepDrawsMarkedFresh(*sampler, mask);
  check(sampler->setActiveRows(nullptr), "mask out");
  mask.clear();
  bool freshOut = sweepDrawsMarkedFresh(*sampler, mask);
  std::snprintf(label, sizeof label,
                "marks: a row back in the likelihood is drawn fresh and "
                "cleared%s",
                at);
  check(freshB && freshOut && everyChainMarks(*sampler, none), label);

  SamplerStateData state;
  sampler->getState(state);
  marksAfter("setState",
             [&] { check(sampler->setState(state, nullptr), "state in"); },
             all);

  // a constant column leaves a side of every split on it empty
  marksAfter("a refused predictor update", [&] {
    const std::vector<double> flat(markN, 0.5);
    const std::size_t which = 0;
    check(sampler->updatePredictor(flat.data(), &which, 1, false, false) ==
            PredictorUpdateResult::rolledBack,
          "marks: a constant column is refused");
  }, none);

  // an unforced update marks the rows whose fit it moves, bit for bit,
  // and those alone: seek a single row whose move a leaf survives
  bool movedSome = false;
  for (std::size_t j = 0; j < markN && !movedSome; ++j) {
    bool fresh = sweepDrawsMarkedFresh(*sampler, mask);
    std::vector<std::vector<double>> before0 = totalsOf(*sampler, 0),
                                     before1 = totalsOf(*sampler, 1);
    std::vector<double> column(data.x.begin(), data.x.begin() + markN);
    column[j] = 1.0 - column[j];
    const std::size_t which = 0;
    if (sampler->updatePredictor(column.data(), &which, 1, false, false) !=
        PredictorUpdateResult::accepted)
      continue;
    std::vector<std::size_t> moved0 = rowsWhoseTotalsMoved(*sampler, 0, before0),
                             moved1 = rowsWhoseTotalsMoved(*sampler, 1, before1);
    // put the column back, forced, so the next try starts from the data
    std::vector<double> original(data.x.begin(), data.x.begin() + markN);
    if (moved0.empty() && moved1.empty()) {
      sampler->updatePredictor(original.data(), &which, 1, true, false);
      continue;
    }
    movedSome = true;
    bool marksMoved = markedRows(*sampler, 0) == moved0 &&
                      markedRows(*sampler, 1) == moved1 &&
                      moved0.size() < markN;
    std::snprintf(label, sizeof label,
                  "marks: an unforced predictor update marks the rows whose "
                  "fit moved and no other, and the sweep after draws them "
                  "fresh and steps the rest%s",
                  at);
    check(fresh && marksMoved && sweepDrawsMarkedFresh(*sampler, mask),
          label);
    marksAfter("a forced predictor refresh", [&] {
      sampler->updatePredictor(original.data(), &which, 1, true, false);
    }, all);
  }
  check(movedSome, "marks: some single-row predictor update moves a fit");

  const std::size_t cutColumn = 1;
  const double cuts[] = {0.25, 0.5, 0.75};
  const double* cutColumns[] = {cuts};
  const std::uint32_t numCuts[] = {3};
  marksAfter("setCutPoints", [&] {
    sampler->setCutPoints(cutColumns, numCuts, &cutColumn, 1, data.x.data());
  }, all);
  marksAfter("sampleTreesFromPrior", [&] { sampler->sampleTreesFromPrior(); },
             all);
  marksAfter("sampleNodeParametersFromPrior",
             [&] { sampler->sampleNodeParametersFromPrior(); }, all);
  marksAfter("setData", [&] {
    check(sampler->setData(data.x.data(), data.binary.data(), markN, created,
                           nullptr, nullptr, 0),
          "data in");
  }, all);
  destroyRngs(rngs);
  printf("ok: marks, the setters%s\n", at);
}

/// The families' own marks: a binomial count install, a negative-binomial
/// shape and a basis install mark every row; a multinomial row is never
/// cleared, its coupling drawing the precisions, so the marks its counts and
/// category offset set cannot be told from those it holds.
void testFamilyMarks() {
  MarkData data;
  const std::vector<std::size_t> all = everyRow(markN), none;
  Results results;
  {
    std::vector<double> trials(markN, 4.0), successes(markN), trials2(markN);
    for (std::size_t i = 0; i < markN; ++i) {
      successes[i] = static_cast<double>(i % 5 == 0 ? 0 : i % 4);
      trials2[i] = trials[i] + 1.0;
    }
    SamplerOptions options;
    options.numTrees = 5;
    options.trials = trials.data();
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 31u);
    ConstantLeafSampler binomial(data.x.data(), successes.data(), markN,
                                 markP, nullptr, nullptr,
                                 ResponseFamily::logistic, 1.0, 3.0, 1.0,
                                 options, &rng);
    binomial.run(1, 0, results);
    bool cleared = everyChainMarks(binomial, none);
    check(binomial.setBinomialCounts(successes.data(), trials2.data()),
          "binomial counts in");
    check(cleared && everyChainMarks(binomial, all),
          "marks: setBinomialCounts marks every row");
    ext_rng_destroy(rng);
  }
  {
    std::vector<double> counts(markN);
    for (std::size_t i = 0; i < markN; ++i)
      counts[i] = static_cast<double>((i * 3) % 7);
    SamplerOptions options;
    options.numTrees = 5;
    options.shape = 4.0;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 41u);
    ConstantLeafSampler nbinom(data.x.data(), counts.data(), markN, markP,
                               nullptr, nullptr, ResponseFamily::nbinom, 1.0,
                               3.0, 1.0, options, &rng);
    nbinom.run(1, 0, results);
    bool cleared = everyChainMarks(nbinom, none);
    check(nbinom.setNegativeBinomialShape(6.0), "shape in");
    check(cleared && everyChainMarks(nbinom, all),
          "marks: a negative-binomial shape marks every row");
    nbinom.run(1, 0, results);
    cleared = everyChainMarks(nbinom, none);
    check(nbinom.setData(data.x.data(), counts.data(), markN, nullptr, nullptr,
                         nullptr, 0),
          "nbinom data in");
    check(cleared && everyChainMarks(nbinom, all),
          "marks: nbinom setData at an unchanged row count, which keeps the "
          "latents, marks every row");
    ext_rng_destroy(rng);
  }
  {
    std::vector<double> levels(2 * markN), levels2(2 * markN);
    for (std::size_t i = 0; i < markN; ++i) {
      double level = data.x[markN + i] > 0.5 ? 1.0 : 0.0;
      levels[2 * i] = 1.0 - level;
      levels[2 * i + 1] = level;
      levels2[2 * i] = level;
      levels2[2 * i + 1] = 1.0 - level;
    }
    SamplerOptions options;
    AmplitudeSpec spec;
    spec.family = ResponseFamily::logistic;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 4;
    spec.forests[1].forest.numTrees = 2;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = levels.data();
    spec.forests[1].numBasisColumns = 2;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 51u);
    ConstantLeafSampler factor(data.x.data(), data.binary.data(), markN,
                               markP, nullptr, nullptr, 1.0, 3.0,
                               0.37804942330213542, options, spec, &rng);
    factor.run(1, 0, results);
    bool cleared = everyChainMarks(factor, none);
    check(factor.setForestBasis(1, levels2.data(), 2), "basis in");
    check(cleared && everyChainMarks(factor, all),
          "marks: a forest basis marks every row");
    ext_rng_destroy(rng);
  }
  {
    const std::size_t K = 3;
    std::vector<int> counts(markN * K, 0);
    std::vector<double> trials(markN, 1);
    for (std::size_t i = 0; i < markN; ++i) {
      counts[(i % K) * markN + i] = 1;
    }
    SamplerOptions options;
    MultinomialSpec spec;
    spec.numCategories = K;
    spec.counts = counts.data();
    spec.trials = trials.data();
    spec.forest.numTrees = 4;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 61u);
    Sampler<ConstantGaussianLeaf> multinomial(data.x.data(), markN, markP,
                                              options, spec, &rng);
    multinomial.run(1, 0, results);
    check(everyChainMarks(multinomial, all),
          "marks: a multinomial row is never cleared");
    ext_rng_destroy(rng);
  }
  printf("ok: marks, the families\n");
}

/// One sweep of \p sampler, then \p set: whether the sweep left exactly
/// \p afterSweep marked on every chain and \p set then exactly \p expected.
template <typename S, typename Set>
bool sweepThenMarks(S& sampler, Set&& set,
                    const std::vector<std::size_t>& expected,
                    const std::vector<std::size_t>& afterSweep = {}) {
  Results results;
  sampler.run(1, 0, results);
  bool swept = everyChainMarks(sampler, afterSweep);
  set();
  return swept && everyChainMarks(sampler, expected);
}

ext_rng* seededRng(std::uint32_t seed) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, seed);
  return rng;
}

// ---- the weights the sampler keeps -----------------------------------------

/// The sampler keeps the weights given at creation and at setData, so the
/// first setWeights after either marks only the rows that changed against
/// them.
void testKeptWeights() {
  MarkData data;
  SamplerOptions options;
  options.numTrees = 5;
  {
    ext_rng* rng = seededRng(111u);
    std::vector<double> created(data.weights), changed(data.weights);
    ConstantLeafSampler sampler(data.x.data(), data.binary.data(), markN,
                                markP, created.data(), nullptr,
                                ResponseFamily::logistic, 1.0, 3.0, 1.0,
                                options, &rng);
    changed[5] = 1.0;  // row 5 was 2
    check(sweepThenMarks(sampler, [&] { sampler.setWeights(changed.data()); },
                         {5}),
          "marks: the first setWeights marks the rows changed against the "
          "creation's weights");
    ext_rng_destroy(rng);
  }
  {
    ext_rng* rng = seededRng(113u);
    std::vector<double> before(data.weights), replaced(markN, 2.0),
      changed(markN, 2.0);
    ConstantLeafSampler sampler(data.x.data(), data.binary.data(), markN,
                                markP, nullptr, nullptr,
                                ResponseFamily::logistic, 1.0, 3.0, 1.0,
                                options, &rng);
    sampler.setWeights(before.data());
    check(sampler.setData(data.x.data(), data.binary.data(), markN,
                          replaced.data(), nullptr, nullptr, 0),
          "data in");
    changed[6] = 1.0;
    check(sweepThenMarks(sampler, [&] { sampler.setWeights(changed.data()); },
                         {6}),
          "marks: setWeights after setData marks the rows changed against the "
          "data's weights");
    ext_rng_destroy(rng);
  }
  printf("ok: marks, the weights kept\n");
}

// ---- the writes that move a fit or a location ------------------------------

/// The writes that move every row's fit or location on families whose marks
/// the augmentation reads: a scale move and the prior hyperparameter draw on a
/// drawn-shape nbinom; a held coefficient prior on a factor forest; a
/// standardization re-derived on a linear leaf; a warm start; a chain's trees
/// sent back to single leaves; and an unforced predictor update on two
/// forests, which marks a row whose total moved in the second forest alone.
void testFitMarks() {
  MarkData data;
  const std::vector<std::size_t> all = everyRow(markN);
  {
    std::vector<double> counts(markN);
    for (std::size_t i = 0; i < markN; ++i)
      counts[i] = static_cast<double>((i * 3) % 7);
    SamplerOptions options;
    options.numTrees = 5;
    options.shape = -1.0;
    ext_rng* rng = seededRng(121u);
    ConstantLeafSampler nbinom(data.x.data(), counts.data(), markN, markP,
                               nullptr, nullptr, ResponseFamily::nbinom, 1.0,
                               3.0, 1.0, options, &rng);
    double min, max;
    nbinom.getAnchor(min, max);
    check(max > min && sweepThenMarks(nbinom, [&] {
            nbinom.setAnchor(min - 1.0, max + 1.0);
          }, all),
          "marks: a scale move marks every row");
    check(sweepThenMarks(nbinom, [&] {
            (void)nbinom.sampleHyperparametersFromPrior(0);
          }, all),
          "marks: the prior hyperparameter draw marks every row");
    SamplerStateData state;
    nbinom.getState(state);
    const std::vector<std::pair<std::size_t, int>> live = {{0, -1}};
    check(sweepThenMarks(nbinom, [&] {
            (void)nbinom.installForests(state, live, data.x.data());
          }, all),
          "marks: a warm start marks every row");
    check(sweepThenMarks(nbinom, [&] { nbinom.chain(0).resetEveryTree(); },
                         all),
          "marks: trees sent back to single leaves mark every row");
    ext_rng_destroy(rng);
  }
  {
    std::vector<double> levels(2 * markN);
    for (std::size_t i = 0; i < markN; ++i) {
      double level = data.x[markN + i] > 0.5 ? 1.0 : 0.0;
      levels[2 * i] = 1.0 - level;
      levels[2 * i + 1] = level;
    }
    SamplerOptions options;
    AmplitudeSpec spec;
    spec.family = ResponseFamily::logistic;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 4;
    spec.forests[1].forest.numTrees = 2;
    spec.forests[1].kind = ForestKind::levels;
    spec.forests[1].basis = levels.data();
    spec.forests[1].numBasisColumns = 2;
    spec.forests[1].sdMultiple = 0.75;
    ext_rng* rng = seededRng(131u);
    ConstantLeafSampler factor(data.x.data(), data.binary.data(), markN,
                               markP, nullptr, nullptr, 1.0, 3.0,
                               0.37804942330213542, options, spec, &rng);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    bool taken = false;
    check(sweepThenMarks(factor, [&] {
            taken = factor.setForestCoefficientPrior(1, true, nan, nan);
          }, all) && taken,
          "marks: a held coefficient prior marks every row");
    ext_rng_destroy(rng);
  }
  {
    std::vector<double> w(markN, 3.0);
    const std::size_t columns[] = {1};
    SamplerOptions options;
    options.numTrees = 5;
    options.leafCovariateColumns = columns;
    options.numLeafCovariates = 1;
    ext_rng* rng = seededRng(141u);
    Sampler<LinearGaussianLeaf> linear(data.x.data(), data.binary.data(),
                                       markN, markP, w.data(), nullptr,
                                       ResponseFamily::logistic, 1.0, 3.0, 1.0,
                                       options, &rng);
    check(sweepThenMarks(linear, [&] {
            (void)linear.rederiveStandardization();
          }, all),
          "marks: a re-derived standardization marks every row");
    ext_rng_destroy(rng);
  }
  {
    SamplerOptions options;
    AmplitudeSpec spec;
    spec.family = ResponseFamily::logistic;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 4;
    spec.forests[1].forest.numTrees = 4;
    ext_rng* rng = seededRng(151u);
    ConstantLeafSampler pair(data.x.data(), data.binary.data(), markN, markP,
                             nullptr, nullptr, 1.0, 3.0, 0.37804942330213542,
                             options, spec, &rng);
    Results results;
    pair.run(10, 0, results);
    // seek a single row's move that a leaf survives and that moves a total
    // in the second forest at a row the first forest's leaves it at
    const std::size_t which = 0;
    std::vector<double> original(data.x.begin(), data.x.begin() + markN);
    bool served = false;
    for (std::size_t j = 0; j < markN && !served; ++j) {
      pair.run(1, 0, results);
      std::vector<std::vector<double>> before = totalsOf(pair, 0);
      std::vector<double> column(original);
      column[j] = 1.0 - column[j];
      if (pair.updatePredictor(column.data(), &which, 1, false, false) !=
          PredictorUpdateResult::accepted)
        continue;
      std::vector<std::size_t> moved = rowsWhoseTotalsMoved(pair, 0, before);
      std::vector<std::vector<double>> first(1, before[0]);
      std::vector<std::size_t> movedFirst =
        rowsWhoseTotalsMoved(pair, 0, first);
      served = moved.size() > movedFirst.size();
      if (served)
        check(markedRows(pair, 0) == moved,
              "marks: an unforced update on two forests marks the rows whose "
              "total moved in either");
      pair.updatePredictor(original.data(), &which, 1, true, false);
    }
    check(served, "marks: some single-row update moves the second forest "
                  "alone at a row");
    ext_rng_destroy(rng);
  }
  printf("ok: marks, the writes that move a fit\n");
}

// ---- forest weights --------------------------------------------------------

/// Under a forest weight other than 1 at any one row no row steps, by sweeps
/// and by grow-from-root, whether the weights are set before the first run,
/// between runs or in the buffer the chain reads; at weights of 1 everywhere
/// every row does. The step is forced and freshLatentsAfterChange off.
void testForestWeightMarks() {
  MarkData data;
  const std::vector<double> ones(markN, 1.0);
  std::vector<double> below(ones), above(ones); // one row's weight not 1
  below[7] = 0.5;
  above[7] = 3.0;
  for (bool grow : {false, true}) {
    SamplerOptions options;
    options.freshLatentsAfterChange = false;
    AmplitudeSpec spec;
    spec.family = ResponseFamily::logistic;
    spec.forests.resize(2);
    spec.forests[0].forest.numTrees = 4;
    spec.forests[1].forest.numTrees = 4;
    ext_rng* rng = seededRng(171u);
    ConstantLeafSampler sampler(
      data.x.data(),
      data.binary.data(),
      markN,
      markP,
      nullptr,
      nullptr,
      1.0,
      3.0,
      0.37804942330213542,
      options,
      spec,
      &rng
    );
    sampler.setLatentMethod(LatentMethod::step);
    // the rows each of the next sweeps steps
    auto steps = [&](std::size_t numSweeps) {
      std::vector<std::uint64_t> stepped;
      for (std::size_t s = 0; s < numSweeps; ++s) {
        const std::uint64_t before = sampler.chain(0).latentStepCounts().steps;
        Results results;
        if (grow)
          sampler.growFromRoot(1);
        else
          sampler.run(1, 0, results);
        stepped.push_back(sampler.chain(0).latentStepCounts().steps - before);
      }
      return stepped;
    };
    using Steps = std::vector<std::uint64_t>;
    const std::string by = grow ? ", by grow-from-root" : ", by sweeps";
    check(
      sampler.setForestWeights(1, below.data()) && steps(3) == Steps{0, 0, 0},
      ("marks: no row steps under a forest weight set before the first "
       "run" +
       by)
        .c_str()
    );
    // the marks a weight leaves are no change made between sweeps: once the
    // weights are 1 again a sampler that takes this state may step
    SamplerStateData state;
    sampler.getState(state);
    check(
      state.chains[0].latentHistory == LatentHistory::unchanged,
      ("marks: a forest weight in place since before the first run is no "
       "change between sweeps" +
       by)
        .c_str()
    );
    check(
      sampler.setForestWeights(1, ones.data()) &&
        steps(3) == Steps{0, markN, markN},
      ("marks: forest weights back at 1 draw every row fresh once and "
       "then step" +
       by)
        .c_str()
    );
    check(
      sampler.setForestWeights(0, above.data()) && steps(3) == Steps{0, 0, 0},
      ("marks: no row steps under a forest weight set between runs" + by)
        .c_str()
    );
    check(
      sampler.setForestWeights(0, nullptr) &&
        steps(3) == Steps{0, markN, markN},
      ("marks: forest weights taken away leave the step" + by).c_str()
    );
    // the sweep that finds the weight starts from latents drawn without it
    std::vector<double> buffer(ones);
    check(
      sampler.setForestWeights(1, buffer.data()) && steps(2) == Steps{0, markN},
      ("marks: forest weights of 1 leave the step" + by).c_str()
    );
    buffer[7] = 0.0;
    check(
      steps(3) == Steps{markN, 0, 0},
      ("marks: a forest weight written into the chain's buffer ends the "
       "step" +
       by)
        .c_str()
    );
    ext_rng_destroy(rng);
  }
  printf("ok: marks, the forest weights\n");
}

// ---- scale, the Student-t df and aft ---------------------------------------

/// The scale moves the conditional of a latent that reads it, so its writes
/// mark every row: sigma on aft, whose censored rows the sweep clears; the
/// Student-t df; the variance forest's prior draw; a scale move under a
/// variance forest, where sigma is not written. An unforced predictor update
/// marks the rows whose variance factor moved. A Student-t row out of the
/// likelihood, counted or not, keeps its mark through a sweep that draws its
/// precision, and a new survival status marks every row.
void testScaleMarks() {
  MarkData data;
  const std::vector<std::size_t> all = everyRow(markN);
  std::vector<double> y(markN);
  for (std::size_t i = 0; i < markN; ++i)
    y[i] = data.x[i] - 0.5 * data.x[markN + i] +
           0.1 * static_cast<double>(i % 5);
  for (WeightsReading reading :
       {WeightsReading::precision, WeightsReading::frequency}) {
    const bool counted = reading == WeightsReading::frequency;
    SamplerOptions options;
    options.numTrees = 5;
    options.residualDf = 3.5;
    options.weightsReading = reading;
    ext_rng* rng = seededRng(161u);
    ConstantLeafSampler student(data.x.data(), y.data(), markN, markP,
                                counted ? data.weights.data() : nullptr,
                                nullptr, ResponseFamily::gaussian, 1.0, 3.0,
                                1.0, options, &rng);
    std::vector<double> mask(markN, 1.0);
    mask[3] = 0.0;
    check(sweepThenMarks(student,
                         [&] { (void)student.setActiveRows(mask.data()); },
                         {3}) &&
            sweepThenMarks(student,
                           [&] { (void)student.setActiveRows(nullptr); }, {3},
                           {3}),
          counted ? "marks: a counted Student-t row out of the likelihood "
                    "keeps its mark"
                  : "marks: a Student-t row out of the likelihood keeps its "
                    "mark");
    check(sweepThenMarks(student, [&] { (void)student.setResidualDf(6.0); },
                         all),
          "marks: a Student-t df marks every row");
    ext_rng_destroy(rng);
  }
  {
    std::vector<double> status(markN, 1.0), status2(markN, 1.0);
    std::vector<std::size_t> uncensored;
    for (std::size_t i = 0; i < markN; ++i) {
      if (i % 4 == 0) status[i] = 0.0;
      else uncensored.push_back(i);
      if (i % 4 == 1) status2[i] = 0.0;
    }
    SamplerOptions options;
    options.numTrees = 5;
    options.numVarianceTrees = 2;
    options.survivalStatus = status.data();
    ext_rng* rng = seededRng(171u);
    ConstantLeafSampler aft(data.x.data(), y.data(), markN, markP, nullptr,
                            nullptr, ResponseFamily::aft, 1.0, 3.0,
                            0.37804942330213542, options, &rng);
    check(sweepThenMarks(aft, [&] { aft.sampleVarianceForestFromPrior(); },
                         all, uncensored),
          "marks: the variance forest's prior draw marks every row");
    // alone, though a host follows it with setResponse, which marks too
    check(sweepThenMarks(aft, [&] { aft.setSurvivalStatus(status2.data()); },
                         all, uncensored),
          "marks: a survival status marks every row");
    ext_rng_destroy(rng);
  }
  {
    std::vector<double> status(markN, 1.0);
    std::vector<std::size_t> uncensored;
    for (std::size_t i = 0; i < markN; ++i)
      if (i % 4 == 0) status[i] = 0.0;
      else uncensored.push_back(i);
    SamplerOptions options;
    options.numTrees = 5;
    options.survivalStatus = status.data();
    ext_rng* rng = seededRng(181u);
    ConstantLeafSampler aft(data.x.data(), y.data(), markN, markP, nullptr,
                            nullptr, ResponseFamily::aft, 1.0, 3.0,
                            0.37804942330213542, options, &rng);
    check(sweepThenMarks(aft, [&] { aft.setSigma(2.0 * aft.sigma(0)); }, all,
                         uncensored),
          "marks: sigma marks every row");
    ext_rng_destroy(rng);
  }
  {
    // every row censored, so a sweep draws and clears every row
    std::vector<double> status(markN, 0.0);
    SamplerOptions options;
    options.numTrees = 5;
    options.numVarianceTrees = 4;
    options.survivalStatus = status.data();
    ext_rng* rng = seededRng(191u);
    ConstantLeafSampler aft(data.x.data(), y.data(), markN, markP, nullptr,
                            nullptr, ResponseFamily::aft, 1.0, 3.0,
                            0.37804942330213542, options, &rng);
    double min, max;
    aft.getAnchor(min, max);
    check(sweepThenMarks(aft, [&] { aft.setAnchor(min - 1.0, max + 1.0); },
                         all),
          "marks: a scale move under a variance forest marks every row");
    Results results;
    aft.run(10, 0, results);
    // seek a single row's move that the leaves survive and that moves the
    // row's variance factor but no mean total
    std::vector<double> original(data.x);
    bool served = false;
    for (std::size_t k = 0; k < markP * markN && !served; ++k) {
      const std::size_t which = k / markN, j = k % markN;
      aft.run(1, 0, results);
      std::vector<std::vector<double>> before = totalsOf(aft, 0);
      std::vector<double> variances(markN), variancesAfter(markN);
      aft.chain(0).currentVarianceFits(false, variances.data());
      std::vector<double> column(original.begin() + which * markN,
                                 original.begin() + (which + 1) * markN);
      column[j] = 1.0 - column[j];
      if (aft.updatePredictor(column.data(), &which, 1, false, false) !=
          PredictorUpdateResult::accepted)
        continue;
      aft.chain(0).currentVarianceFits(false, variancesAfter.data());
      std::vector<std::size_t> moved = rowsWhoseTotalsMoved(aft, 0, before);
      for (std::size_t i = 0; i < markN; ++i)
        if (variances[i] != variancesAfter[i] &&
            !std::binary_search(moved.begin(), moved.end(), i))
          served = true;
      if (served) {
        for (std::size_t i = 0; i < markN; ++i)
          if (variances[i] != variancesAfter[i]) moved.push_back(i);
        std::sort(moved.begin(), moved.end());
        moved.erase(std::unique(moved.begin(), moved.end()), moved.end());
        check(markedRows(aft, 0) == moved,
              "marks: an unforced update marks the rows whose mean total or "
              "variance factor moved");
      }
      column[j] = original[which * markN + j];
      aft.updatePredictor(column.data(), &which, 1, true, false);
    }
    check(served, "marks: some single-row update moves a variance factor "
                  "alone at a row");
    ext_rng_destroy(rng);
  }
  printf("ok: marks, the scale\n");
}

// ---- hooks and threads -----------------------------------------------------

/// Inside a sweep hook: the chain view's offset marks every row of its own
/// chain at once, and the same sweep's refresh clears them.
void testHookMarks() {
  MarkData data;
  std::vector<ext_rng*> rngs;
  auto sampler = drawnLogistic(data, 1, rngs, 71u);
  const std::vector<std::size_t> all = everyRow(markN), none;
  bool clearAtEntry = true, markedAfter = true;
  auto body = [&](ChainView& view, std::size_t c, std::size_t, bool) {
    clearAtEntry = clearAtEntry && markedRows(*sampler, c) == none;
    view.setOffsetHoldingScale(data.offset.data());
    markedAfter = markedAfter && markedRows(*sampler, c) == all;
    return false;
  };
  SweepHook hook = sweepHookOf(body);
  Results results;
  sampler->run(2, 0, results, {}, hook);
  check(clearAtEntry && markedAfter && everyChainMarks(*sampler, none),
        "marks: the view's offset marks every row inside the hook, and the "
        "sweep's refresh clears them");
  destroyRngs(rngs);
  printf("ok: marks inside the hook\n");
}

/// The shared level move on a probit sampler of two chains on two threads,
/// made by chain 0 alone: it marks every row of chain 0 and none of chain 1,
/// and each sweep's refresh clears the marks it left.
void testLevelMoveMarks() {
  MarkData data;
  const std::size_t numChains = 2;
  SamplerOptions options;
  options.numTrees = 5;
  options.numChains = numChains;
  options.numThreads = 2;
  std::vector<ext_rng*> rngs(numChains);
  for (std::size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 81u + static_cast<std::uint32_t>(c));
  }
  ConstantLeafSampler sampler(data.x.data(), data.binary.data(), markN, markP,
                              nullptr, nullptr, ResponseFamily::probit, 1.0,
                              3.0, 1.0, options, rngs.data());
  Results results;
  sampler.run(1, 0, results);
  const std::vector<std::size_t> all = everyRow(markN), none;
  // per chain, written by that chain's thread alone
  struct Seen {
    std::vector<double> buffer;
    bool clearAtEntry = true, marked = true;
    std::size_t moves = 0, calls = 0;
  };
  std::vector<Seen> seen(numChains);
  for (Seen& s : seen) s.buffer.assign(markN, 0.0);
  auto body = [&](ChainView& view, std::size_t c, std::size_t, bool) {
    Seen& s = seen[c];
    ++s.calls;
    s.clearAtEntry = s.clearAtEntry && markedRows(sampler, c) == none;
    bool moved = false;
    if (c == 0) {
      double S = 0.0;
      moved = view.drawSharedLevelShift(1.0, 0.0, s.buffer.data(), &S) ==
                LevelShiftOutcome::done &&
              S != 0.0;
      if (moved) ++s.moves;
    }
    s.marked = s.marked && markedRows(sampler, c) == (moved ? all : none);
    return false;
  };
  SweepHook hook = sweepHookOf(body);
  sampler.run(4, 6, results, {}, hook);
  check(seen[0].calls == 10 && seen[1].calls == 10 && seen[0].moves > 0 &&
          seen[0].clearAtEntry && seen[1].clearAtEntry && seen[0].marked &&
          seen[1].marked && everyChainMarks(sampler, none),
        "marks: the level move on a threaded probit run marks every row of "
        "its own chain and none of the other's, and the sweep clears them");
  destroyRngs(rngs);
  printf("ok: marks, the level move on two threads\n");
}

// ---- copies ----------------------------------------------------------------

/// The marks a state carries to a sampler it is installed in, over two
/// chains. At weights past the accept-or-keep step's floor the state lists the
/// rows marked, here the masked one, and a sampler that has run no sweep holds
/// exactly those. At weights below it the state lists none, no draw reading
/// them. A state stored before the first sweep, and one put into a sampler
/// that has swept, leaves every row marked.
void testCopyMarks() {
  MarkData data;
  const std::vector<double> large(markN, 3000.0);
  std::vector<double> mask(markN, 1.0);
  mask[5] = 0.0;
  struct Case {
    const char* name;
    const double* weights;
    std::size_t originalSweeps, copySweeps;
    std::vector<std::size_t> recorded, held;
  };
  const Case cases[] = {
    {"a fresh sampler at large weights", large.data(), 1, 0, {5}, {5}},
    {"a fresh sampler at small weights", data.weights.data(), 1, 0, {}, {}},
    {"a state of no sweeps", large.data(), 0, 0, {}, everyRow(markN)},
    {"a sampler that has swept", large.data(), 1, 1, {5}, everyRow(markN)}};
  for (const Case& c : cases) {
    std::vector<ext_rng*> rngs, copyRngs;
    auto original =
      drawnLogistic(data, 2, rngs, 91u, c.weights, c.originalSweeps);
    check(original->setActiveRows(mask.data()), "mask in");
    auto copy = drawnLogistic(data, 2, copyRngs, 101u, c.weights, c.copySweeps);
    SamplerStateData state;
    original->getState(state);
    bool recorded = true;
    for (const ChainStateData& chain : state.chains)
      recorded = recorded && chain.markedRows == c.recorded;
    check(copy->setState(state, nullptr), "state in");
    std::string name(c.name);
    check(recorded && everyChainMarks(*copy, c.held),
          (name + ": the marks the state lists and the copy holds").c_str());
    state.chains[1].markedRows.push_back(markN);
    check(!copy->setState(state, nullptr),
          (name + ": a marked row past the last is refused").c_str());
    destroyRngs(rngs);
    destroyRngs(copyRngs);
  }
  printf("ok: marks, a copy\n");
}

// ---- cancels and restores --------------------------------------------------

/// A cancel polled inside a Polya-Gamma refresh, the cancel's second call
/// falling in its third row (each row's count is about half
/// InterruptPoll::pollDraws). On logistic and a fixed nbinom shape the two rows
/// drawn are cleared and the rest stay marked, and the next sweep draws and
/// clears them; on a drawn nbinom shape the refresh puts every omega back,
/// and every mark with it. Every row is marked before the canceled sweep by
/// a no-op offset, so a refresh that cleared a mark it had not drawn, or a
/// restore that left the drawn rows cleared, shows. The split is forced, so that
/// every row is the sum of its units at any log-odds.
void testCancelMarks() {
  const std::size_t n = 6;
  const double count = 30000.0;
  std::vector<double> x = {0.1, 0.5, 0.9, 0.3, 0.7, 0.2};
  std::vector<double> binary = {0, 1, 0, 1, 1, 0}, half(n);
  for (std::size_t i = 0; i < n; ++i)
    half[i] = 0.5 * count + static_cast<double>(i);
  std::vector<double> large(n, count), weights(n, count), zero(n, 0.0);
  struct Case {
    const char* name;
    ResponseFamily family;
    const double* y;
    const double* w;
    double shape;
  };
  const Case cases[] = {
    {"logistic", ResponseFamily::logistic, binary.data(), weights.data(), -1.0},
    {"fixed nbinom", ResponseFamily::nbinom, half.data(), nullptr,
     0.5 * count},
    {"drawn nbinom", ResponseFamily::nbinom, large.data(), nullptr, -1.0}};
  for (const Case& c : cases) {
    std::string name(c.name);
    SamplerOptions options;
    options.numTrees = 5;
    options.shape = c.shape;
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 20261004u);
    ConstantLeafSampler sampler(x.data(), c.y, n, 1, c.w, nullptr, c.family,
                                1.0, 3.0, 1.0, options, &rng);
    sampler.setLatentMethod(LatentMethod::split);
    sampler.setGammaRowTestSettings(everyRowPolyaGamma);
    Results none;
    sampler.run(1, 0, none);
    bool cleared = everyChainMarks(sampler, {});
    sampler.setOffset(zero.data(), false);
    std::vector<double> before(sampler.latents(0), sampler.latents(0) + n);
    int calls = 0;
    std::function<bool()> cancel = [&calls]() { return ++calls >= 2; };
    bool stopped = sampler.chain(0).run(1, 0, none, nullptr, 0, &cancel);
    bool omegaBack = std::equal(before.begin(), before.end(),
                                sampler.latents(0));
    bool drawn = c.shape > 0.0 || c.family == ResponseFamily::logistic;
    const std::vector<std::size_t> expected =
      drawn ? std::vector<std::size_t>{2, 3, 4, 5} : everyRow(n);
    check(cleared && stopped && calls == 2 && omegaBack != drawn &&
            markedRows(sampler, 0) == expected,
          (name + (drawn ? ": a cancel leaves the rows it had not drawn "
                           "marked"
                         : ": a refresh put back puts every omega and mark "
                           "back")).c_str());
    sampler.run(1, 0, none);
    check(everyChainMarks(sampler, {}),
          (name + ": the next sweep draws and clears every marked row")
            .c_str());
    ext_rng_destroy(rng);
  }
  printf("ok: marks through a canceled refresh\n");
}

// ---- the inventory ---------------------------------------------------------

/// How an entry that writes a sampler stands toward the marks.
enum class Entry {
  marks,     ///< reaches a setter the tests above show marking
  sweeps,    ///< runs sweeps, whose refresh draws and clears
  noRow,     ///< writes nothing a row's latent conditional reads
  reads,     ///< writes no sampler
};

/// Every entry the R bridge registers and the flat C API and chain view
/// declare, with its standing; the reason is the one a reviewer checks.
const std::map<std::string, std::pair<Entry, const char*>>& entryTable() {
  using E = Entry;
  static const std::map<std::string, std::pair<Entry, const char*>> table = {
    // creation: every row starts marked
    {"dbarts_bartcore_create", {E::marks, "creation"}},
    {"dbarts_bartcore_createDataHandle", {E::reads, "data only"}},
    {"dbarts_bartcore_createFromHandle", {E::marks, "creation"}},
    {"dbarts_deepCopy", {E::reads, "copies an R object"}},
    {"dbarts_bartcore_allWithin", {E::reads, "compares an R vector's values"}},
    // the conditioning writes
    {"dbarts_bartcore_setCounts", {E::marks, "Chain::setCounts"}},
    {"dbarts_bartcore_setCategoryOffset",
     {E::marks, "Chain::setCategoryOffset"}},
    {"dbarts_bartcore_setForestBasis", {E::marks, "Chain::setForestBasis"}},
    {"dbarts_bartcore_setActiveRows", {E::marks, "Chain::setActiveRows"}},
    {"dbarts_bartcore_setOffset", {E::marks, "Chain::setOffset"}},
    {"dbarts_bartcore_setResponse", {E::marks, "Chain::setResponse"}},
    {"dbarts_bartcore_setData", {E::marks, "ResponseModel::setData"}},
    {"dbarts_bartcore_setWeights", {E::marks, "Chain::setWeights"}},
    {"dbarts_bartcore_setPredictor", {E::marks, "the fit rebuild"}},
    {"dbarts_bartcore_updatePredictor", {E::marks, "the fit rebuild"}},
    {"dbarts_bartcore_updatePredictorPerObservation",
     {E::marks, "the fit rebuild"}},
    {"dbarts_bartcore_updatePredictorPerObservationJointly",
     {E::marks, "the fit rebuild"}},
    {"dbarts_bartcore_setCutPoints", {E::marks, "Chain::forceRefreshTrees"}},
    {"dbarts_bartcore_setState", {E::marks, "Chain::setState"}},
    {"dbarts_bartcore_installForests", {E::marks, "Chain::installForest"}},
    {"dbarts_bartcore_sampleTreesFromPrior",
     {E::marks, "Chain::sampleTreesFromPrior"}},
    {"dbarts_bartcore_sampleLeafParametersFromPrior",
     {E::marks, "Chain::sampleNodeParametersFromPrior"}},
    {"dbarts_bartcore_sampleHyperparametersFromPrior",
     {E::marks, "a drawn shape or DART's trees"}},
    {"dbarts_bartcore_setModel",
     {E::marks, "a shape, a Student-t df or a held sigma"}},
    {"dbarts_bartcore_setModelForests",
     {E::marks, "a held sigma (Chain::setSigma)"}},
    {"dbarts_bartcore_setSigma", {E::marks, "Chain::setSigma"}},
    {"dbarts_bartcore_sampleVarianceForestFromPrior",
     {E::marks, "Chain::sampleVarianceForestFromPrior"}},
    {"dbarts_bartcore_setForestCoefficient",
     {E::marks, "a held coefficient moves the fit"}},
    {"dbarts_bartcore_anchor", {E::marks, "Chain::moveScale"}},
    {"dbarts_bartcore_setForestWeights",
     {E::marks,
      "Chain::setForestWeights, and every sweep under a weight "
      "other than 1"}},
    // sweeps
    {"dbarts_bartcore_run", {E::sweeps, "sweeps"}},
    {"dbarts_bartcore_runWithCallback", {E::sweeps, "sweeps"}},
    {"dbarts_bartcore_growFromRoot",
     {E::sweeps, "each sweep draws every latent before its trees"}},
    // writes no row's conditional reads
    // (a prior moves no fit; this holds for one fixed or drawn given the
    // leaves, as any other rule leaves no joint distribution to keep)
    {"dbarts_bartcore_setLeafPrior", {E::noRow, "a prior"}},
    {"dbarts_bartcore_setForestK", {E::noRow, "a prior"}},
    {"dbarts_bartcore_setForestSd", {E::noRow, "a prior; no leaf moves"}},
    {"dbarts_bartcore_setForestTreePrior", {E::noRow, "a prior"}},
    {"dbarts_bartcore_setFittingLeafPrior", {E::noRow, "a prior"}},
    {"dbarts_bartcore_setMoveSettings", {E::noRow, "proposal settings"}},
    {"dbarts_bartcore_setControl", {E::noRow, "run settings"}},
    {"dbarts_bartcore_setTestPredictor", {E::noRow, "test rows"}},
    {"dbarts_bartcore_setTestBases", {E::noRow, "test rows"}},
    {"dbarts_bartcore_setTestOffset", {E::noRow, "test rows"}},
    {"dbarts_bartcore_linkTestOffset", {E::noRow, "test rows"}},
    {"dbarts_bartcore_setTestPredictorAndOffset", {E::noRow, "test rows"}},
    {"dbarts_bartcore_setCategoryTestOffset", {E::noRow, "test rows"}},
    {"dbarts_bartcore_setMonotoneCountHooks", {E::noRow, "a hook"}},
    {"dbarts_bartcore_setTestStoreHooks", {E::noRow, "a hook"}},
    {"dbarts_bartcore_setSweepCheckHook", {E::noRow, "a hook"}},
    {"dbarts_bartcore_setPredictParallelCutoff", {E::noRow, "a setting"}},
    {"dbarts_setSIMDInstructionSet", {E::noRow, "a setting"}},
    {"dbarts_finalize", {E::noRow, "destroys the sampler"}},
    {"dbarts_assignInPlace", {E::reads, "an R object"}},
    // reads
    {"dbarts_bartcore_numForests", {E::reads, ""}},
    {"dbarts_bartcore_categoryCounts", {E::reads, ""}},
    {"dbarts_bartcore_numTestObservations", {E::reads, ""}},
    {"dbarts_bartcore_numTreesInForest", {E::reads, ""}},
    {"dbarts_bartcore_getForestAmplitudes", {E::reads, ""}},
    {"dbarts_bartcore_getForestFits", {E::reads, ""}},
    {"dbarts_bartcore_getFitsWithoutOffset", {E::reads, ""}},
    {"dbarts_bartcore_getVariance", {E::reads, ""}},
    {"dbarts_bartcore_getLeafPrior", {E::reads, ""}},
    {"dbarts_bartcore_getForestVariableCounts", {E::reads, ""}},
    {"dbarts_checkFitCallback", {E::reads, "a callback's arguments"}},
    {"dbarts_testFitCallback", {E::reads, "a test helper"}},
    {"dbarts_testFitCallbackFailure", {E::reads, "a test helper"}},
    {"dbarts_bartcore_getColumnFlags", {E::reads, ""}},
    {"dbarts_bartcore_getSigmas", {E::reads, ""}},
    {"dbarts_bartcore_getShape", {E::reads, ""}},
    {"dbarts_bartcore_getLatentStepCounts", {E::reads, ""}},
    {"dbarts_bartcore_setLatentMethod",
     {E::noRow, "how a row's latent is drawn, not its conditional"}},
    {"dbarts_bartcore_setLatentTestSettings",
     {E::noRow, "test settings of the draws' decisions and rule"}},
    {"dbarts_bartcore_setGammaRowTestSettings",
     {E::noRow, "which latents a row takes, not their conditional"}},
    {"dbarts_bartcore_getGammaBlockCounts", {E::reads, ""}},
    {"dbarts_bartcore_leafCovariateInfiniteMessage", {E::reads, ""}},
    {"dbarts_bartcore_isValidPointer", {E::reads, ""}},
    {"dbarts_bartcore_flatSets", {E::reads, ""}},
    {"dbarts_bartcore_flatSigma", {E::reads, ""}},
    {"dbarts_bartcore_keptDraws", {E::reads, ""}},
    {"dbarts_bartcore_setKeptDraws",
     {E::reads, "the bridge's record of the kept draws, not the sampler"}},
    {"dbarts_bartcore_clearFlatSets",
     {E::reads, "the bridge's record of the C API's sets, not the sampler"}},
    {"dbarts_bartcore_clearFlatSigma",
     {E::reads, "the bridge's record of the C API's sets, not the sampler"}},
    {"dbarts_bartcore_getLatents", {E::reads, ""}},
    {"dbarts_bartcore_drawLatents", {E::reads, "a draw on no sampler"}},
    {"dbarts_bartcore_workingResponse", {E::reads, ""}},
    {"dbarts_bartcore_predict", {E::reads, ""}},
    {"dbarts_bartcore_predictPerForest", {E::reads, ""}},
    {"dbarts_bartcore_getTrees", {E::reads, ""}},
    {"dbarts_bartcore_storeState", {E::reads, ""}},
    {"dbarts_bartcore_derivedRecords", {E::reads, ""}},
    {"dbarts_bartcore_printTrees", {E::reads, ""}},
    {"dbarts_bartcore_getSumsOfSquaredResiduals", {E::reads, ""}},
    {"dbarts_makeModelMatrixFromDataFrame", {E::reads, ""}},
    {"dbarts_linearModelSumOfSquares", {E::reads, "a regression on no sampler"}},
    {"dbarts_guessNumCores", {E::reads, ""}},
    {"dbarts_physicalMemory", {E::reads, ""}},
    {"dbarts_bartcore_lastPredictPartition", {E::reads, ""}},
    {"dbarts_bartcore_lastTestFitPartition", {E::reads, ""}},
    {"dbarts_bartcore_columnStorageIsSparse", {E::reads, ""}},
    {"dbarts_getMaxSIMDInstructionSet", {E::reads, ""}},
    {"dbarts_buildInfo", {E::reads, ""}},
    {"dbarts_mathLibrary", {E::reads, ""}},
    {"dbarts_normalCdf", {E::reads, "a test helper"}},
    {"dbarts_assertBound", {E::reads, "a test helper"}},
    // the flat C API
    {"dbarts_apiMajorVersion", {E::reads, ""}},
    {"dbarts_apiMinorVersion", {E::reads, ""}},
    {"dbarts_apiHash", {E::reads, ""}},
    {"dbarts_lastErrorMessage", {E::reads, ""}},
    {"dbarts_statusString", {E::reads, ""}},
    {"dbarts_sampler_spec_init", {E::reads, ""}},
    {"dbarts_sampler_create", {E::noRow, "creates a sampler"}},
    {"dbarts_sampler_destroy", {E::noRow, "destroys the sampler"}},
    {"dbarts_sampler_run", {E::sweeps, "sweeps"}},
    {"dbarts_sampler_sampleTreesFromPrior",
     {E::marks, "Chain::sampleTreesFromPrior"}},
    {"dbarts_sampler_setDrawCallback", {E::noRow, "a hook"}},
    {"dbarts_sampler_setSweepHook", {E::noRow, "a hook"}},
    {"dbarts_sampler_setResponse", {E::marks, "Chain::setResponse"}},
    {"dbarts_sampler_setOffset", {E::marks, "Chain::setOffset"}},
    {"dbarts_sampler_setTestOffset", {E::noRow, "test rows"}},
    {"dbarts_sampler_setSigma", {E::marks, "Chain::setSigma"}},
    {"dbarts_sampler_getSigmas", {E::reads, ""}},
    {"dbarts_sampler_getLatents", {E::reads, ""}},
    {"dbarts_sampler_predict", {E::reads, ""}},
    {"dbarts_sampler_setTreeStorage", {E::noRow, "a setting"}},
    {"dbarts_sampler_printTrees", {E::reads, ""}},
    {"dbarts_sampler_setNumThreads", {E::noRow, "a setting"}},
    {"dbarts_sampler_setVerbose", {E::noRow, "a setting"}},
    {"dbarts_sampler_info_init", {E::reads, ""}},
    {"dbarts_sampler_getInfo", {E::reads, ""}},
    // the chain view
    {"dbarts_chain_view::setOffset", {E::marks, "Chain::setOffset"}},
    {"dbarts_chain_view::setSigma", {E::marks, "Chain::setSigma"}},
    {"dbarts_chain_view::drawSharedLevelShift", {E::marks, "Chain::setOffset"}}
  };
  return table;
}

#define DBARTS_MARKS_C_NAME(ret, name, params, args) #name,
#define DBARTS_MARKS_VIEW_NAME(ret, name, params) "dbarts_chain_view::" #name,

/// The bridge's registered entries, read from its registration table, and
/// the flat C API's and the chain view's, expanded from their lists.
std::set<std::string> registeredEntries(bool& readable) {
  std::set<std::string> entries = {
    DBARTS_C_API_LIST(DBARTS_MARKS_C_NAME)
    DBARTS_CHAIN_VIEW_OPS(DBARTS_MARKS_VIEW_NAME)};
  std::ifstream file(DBARTS_SOURCE_ROOT "/src/R_interface.cpp");
  readable = file.is_open();
  std::stringstream text;
  if (readable) text << file.rdbuf();
  const std::string source = text.str();
  const std::regex def("DEF_FUNC\\(\\s*\"([^\"]+)\"");
  std::size_t numBridge = 0;
  for (std::sregex_iterator it(source.begin(), source.end(), def), end;
       it != end; ++it, ++numBridge)
    entries.insert((*it)[1].str());
  readable = readable && numBridge > 40;
  return entries;
}

/// Every entry that can write a sampler is in the table, so an entry added
/// later fails here until it is classified, and the table names no entry
/// that no longer exists.
void testInventory() {
  bool readable = false;
  std::set<std::string> entries = registeredEntries(readable);
  check(readable, "marks inventory: the bridge's registration table reads");
  std::string missing, stale;
  for (const std::string& entry : entries)
    if (entryTable().count(entry) == 0) missing += " " + entry;
  for (const auto& [entry, standing] : entryTable())
    if (entries.count(entry) == 0) stale += " " + entry;
  if (!missing.empty())
    printf("  entries with no standing on the marks:%s\n", missing.c_str());
  if (!stale.empty())
    printf("  standings for entries that do not exist:%s\n", stale.c_str());
  check(missing.empty() && stale.empty(),
        "marks inventory: every bridge and C API entry has a standing");
  printf("ok: marks inventory\n");
}

}  // namespace

void runMarksTests() {
  testSetterMarks({});
  std::vector<double> fractional(markN);
  for (std::size_t i = 0; i < markN; ++i)
    fractional[i] = 0.25 + 0.125 * static_cast<double>(i % 5) +
                    (i % 3 == 0 ? 1.5 : 0.0);
  testSetterMarks(fractional);
  testFamilyMarks();
  testKeptWeights();
  testFitMarks();
  testForestWeightMarks();
  testScaleMarks();
  testHookMarks();
  testLevelMoveMarks();
  testCopyMarks();
  testCancelMarks();
  testInventory();
}
