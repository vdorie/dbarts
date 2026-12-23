// SamplerShape oracle: the shape must agree with the sampler's own accessor on
// every field, over every construction path. A swapped or forgotten fill line
// shows up here rather than as a mis-sized buffer in the bridge.

#include "common.hpp"

namespace {

/// One field, named in the failure message so a mismatch identifies itself.
void checkField(bool matches, const char* path, const char* field) {
  char what[128];
  std::snprintf(what, sizeof what, "shape (%s): %s", path, field);
  check(matches, what);
}

/// The oracle. Every SamplerShape field but two has an accessor of its own name
/// on Sampler, so the comparison is one macro per field.
#define CHECK_SHAPE_FIELD(field) \
  checkField(shape.field == sampler.field(), path, #field)

template <typename L, typename ResidT>
void checkShapeMatchesAccessors(const Sampler<L, ResidT>& sampler,
                                const char* path) {
  SamplerShape shape = sampler.shape();

  CHECK_SHAPE_FIELD(numObservations);
  CHECK_SHAPE_FIELD(numPredictors);
  CHECK_SHAPE_FIELD(numTestObservations);
  CHECK_SHAPE_FIELD(numChains);
  CHECK_SHAPE_FIELD(numThreads);
  CHECK_SHAPE_FIELD(numTrees);
  CHECK_SHAPE_FIELD(numForests);
  CHECK_SHAPE_FIELD(numLeafCovariates);
  CHECK_SHAPE_FIELD(leafCovariateColumns);
  CHECK_SHAPE_FIELD(numReportedLocations);
  CHECK_SHAPE_FIELD(numVariableCountForests);
  checkField(shape.numAmplitudes == sampler.totalAmplitudes(), path,
             "numAmplitudes");
  CHECK_SHAPE_FIELD(numOrdinalThresholds);
  CHECK_SHAPE_FIELD(drawsShape);
  CHECK_SHAPE_FIELD(savedTreeCapacity);
  checkField(shape.numSavedDraws == sampler.filledSavedDraws(), path,
             "numSavedDraws");
  CHECK_SHAPE_FIELD(responseKind);
  CHECK_SHAPE_FIELD(leafModel);
  CHECK_SHAPE_FIELD(monotoneDirections);
  CHECK_SHAPE_FIELD(monotonePrior);
  CHECK_SHAPE_FIELD(hasVarianceForest);
  CHECK_SHAPE_FIELD(usesFunctionLeaves);
  CHECK_SHAPE_FIELD(kIsSampled);
  CHECK_SHAPE_FIELD(usesDart);
  CHECK_SHAPE_FIELD(supportsResponseMutation);
  CHECK_SHAPE_FIELD(supportsForestWeights);
  CHECK_SHAPE_FIELD(supportsCountsMutation);
  CHECK_SHAPE_FIELD(holdsTrials);
  CHECK_SHAPE_FIELD(testFitsAreDefined);
  CHECK_SHAPE_FIELD(forestReportingIsDefined);
}

#undef CHECK_SHAPE_FIELD

/// A fixture whose columns all carry signal, so trees split and the shape is
/// read off a sampler that has actually run.
struct ShapeFixture {
  static constexpr size_t n = 150, p = 4;
  std::vector<double> x, y, xTest, z;

  ShapeFixture() : x(n * p), y(n), xTest(20 * p), z(n) {
    for (double& v : x) v = runif01();
    for (double& v : xTest) v = runif01();
    for (size_t i = 0; i < n; ++i) {
      z[i] = runif01() < 0.5 ? 1.0 : 0.0;
      y[i] = std::sin(3.0 * x[i]) + x[i + n] + z[i] + 0.2 * runif01();
    }
  }
};

/// A short run before the read, so the state-dependent fields
/// (savedTreeCapacity in particular) are exercised past their initial values.
template <typename L>
void runBriefly(Sampler<L>& sampler, size_t numTestObservations) {
  SamplerShape shape = sampler.shape();
  const size_t numSamples = 4;
  size_t slab = shape.numReportedLocations * shape.numChains * numSamples;
  std::vector<double> trainingFits(shape.numObservations * slab);
  std::vector<double> testFits(
    numTestObservations * slab + 1);  // + 1 keeps a zero-row buffer addressable
  std::vector<std::uint32_t> variableCounts(
    shape.numPredictors * shape.numVariableCountForests * numSamples *
    shape.numChains);
  std::vector<double> sigma(numSamples * shape.numChains);

  Results results;
  results.sigma = sigma.data();
  results.trainingFits = trainingFits.data();
  results.testFits = numTestObservations > 0 ? testFits.data() : nullptr;
  results.variableCounts = variableCounts.data();
  results.numReportedLocations = shape.numReportedLocations;
  results.numVariableCountForests = shape.numVariableCountForests;
  sampler.run(5, numSamples, results);
}

// The plain constant-leaf gaussian sampler, in the configuration that moves
// the most fields at once: several chains, saved trees, dart, a sampled k,
// and a test set.
void testConstantGaussian(ShapeFixture& fixture) {
  const size_t numChains = 2, numTest = 20;
  ext_rng* rngs[numChains];
  for (size_t c = 0; c < numChains; ++c) {
    rngs[c] = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rngs[c], 8100 + static_cast<std::uint32_t>(c));
  }

  SamplerOptions options;
  options.numTrees = 12;
  options.numChains = numChains;
  options.keepTrees = true;
  options.numSamplesToStore = 4;
  options.useDart = true;
  options.updateK = true;

  Sampler<ConstantGaussianLeaf> sampler(
    fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
    nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0, 0.37804942330213542,
    options, rngs);
  sampler.setTestPredictors(fixture.xTest.data(), numTest);

  SamplerShape shape = sampler.shape();
  check(shape.numForests == 1, "shape: constant gaussian is single-forest");
  check(shape.numReportedLocations == 1,
        "shape: constant gaussian reports one location");
  check(shape.testFitsAreDefined,
        "shape: constant gaussian test fits are defined");
  check(!shape.supportsForestWeights,
        "shape: a single-forest sampler admits no per-forest weight");
  check(!shape.supportsCountsMutation,
        "shape: a single-forest sampler owns no count response");
  check(!shape.holdsTrials, "shape: a gaussian response holds no trials");
  check(shape.usesDart && shape.kIsSampled, "shape: dart and sampled k");
  check(!shape.usesFunctionLeaves, "shape: constant leaf is not function-valued");
  check(shape.leafModel == LeafModelKind::constant,
        "shape: constant leaf tag");
  checkShapeMatchesAccessors(sampler, "constant gaussian, before run");

  runBriefly(sampler, numTest);
  check(sampler.shape().savedTreeCapacity == 4,
        "shape: saved-tree capacity after a run");
  checkShapeMatchesAccessors(sampler, "constant gaussian, after run");

  for (size_t c = 0; c < numChains; ++c) ext_rng_destroy(rngs[c]);
  printf("ok: shape matches the accessors, constant gaussian\n");
}

// Vector- and function-parameter leaves, which are the only paths where the
// leaf covariate designation and usesFunctionLeaves are nonzero/true.
void testLeafCovariateSamplers(ShapeFixture& fixture) {
  const size_t covariateColumns[] = {2, 3};

  SamplerOptions options;
  options.numTrees = 8;
  options.leafCovariateColumns = covariateColumns;
  options.numLeafCovariates = 2;

  {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 8110);
    Sampler<LinearGaussianLeaf> sampler(
      fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
      nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
      0.37804942330213542, options, &rng);
    SamplerShape shape = sampler.shape();
    check(shape.numLeafCovariates == 2, "shape: linear leaf covariate count");
    check(shape.leafCovariateColumns != nullptr &&
            shape.leafCovariateColumns[0] == 2 &&
            shape.leafCovariateColumns[1] == 3,
          "shape: linear leaf covariate columns");
    check(!shape.usesFunctionLeaves,
          "shape: linear leaf is not function-valued");
    // the tag the calibration surface qualifies its reported prior sd with;
    // usesFunctionLeaves cannot stand in for it, since it splits the four
    // leaf models one against three
    check(shape.leafModel == LeafModelKind::linear, "shape: linear leaf tag");
    checkShapeMatchesAccessors(sampler, "linear leaf");
    ext_rng_destroy(rng);
  }

  {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 8111);
    SamplerOptions gpOptions = options;
    gpOptions.gpLeaves = true;
    Sampler<GPGaussianLeaf> sampler(
      fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
      nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
      0.37804942330213542, gpOptions, &rng);
    check(sampler.shape().usesFunctionLeaves,
          "shape: gp leaf is function-valued");
    check(sampler.shape().leafModel == LeafModelKind::gp, "shape: gp leaf tag");
    checkShapeMatchesAccessors(sampler, "gp leaf");
    ext_rng_destroy(rng);
  }
  printf("ok: shape matches the accessors, linear and gp leaves\n");
}

// The response families that move a shape field of their own: ordinal carries
// K - 1 cutpoints, and a variance forest flips hasVarianceForest.
void testResponseSurfaces(ShapeFixture& fixture) {
  {
    const size_t K = 4;
    std::vector<double> yOrdinal(ShapeFixture::n);
    for (size_t i = 0; i < ShapeFixture::n; ++i)
      yOrdinal[i] = static_cast<double>(1 + i % K);

    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 8120);
    SamplerOptions options;
    options.numTrees = 8;
    options.numCategories = K;
    Sampler<ConstantGaussianLeaf> sampler(
      fixture.x.data(), yOrdinal.data(), ShapeFixture::n, ShapeFixture::p,
      nullptr, nullptr, ResponseFamily::ordinal, 1.0, 3.0,
      0.37804942330213542, options, &rng);
    SamplerShape shape = sampler.shape();
    check(shape.numOrdinalThresholds == K - 1, "shape: ordinal cutpoint count");
    check(shape.responseKind == ResponseKind::ordinal, "shape: ordinal kind");
    checkShapeMatchesAccessors(sampler, "ordinal");
    ext_rng_destroy(rng);
  }

  {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 8121);
    SamplerOptions options;
    options.numTrees = 8;
    options.numVarianceTrees = 5;
    Sampler<ConstantGaussianLeaf> sampler(
      fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
      nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
      0.37804942330213542, options, &rng);
    check(sampler.shape().hasVarianceForest,
          "shape: heteroscedastic variance forest");
    checkShapeMatchesAccessors(sampler, "heteroscedastic");
    ext_rng_destroy(rng);
  }

  {
    std::vector<double> counts(ShapeFixture::n);
    for (size_t i = 0; i < ShapeFixture::n; ++i)
      counts[i] = static_cast<double>(i % 5);
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 8122);
    SamplerOptions options;
    options.numTrees = 8;
    options.shape = 0.0;  // drawn
    Sampler<ConstantGaussianLeaf> sampler(
      fixture.x.data(), counts.data(), ShapeFixture::n, ShapeFixture::p,
      nullptr, nullptr, ResponseFamily::nbinom, 1.0, 3.0,
      0.37804942330213542, options, &rng);
    check(sampler.shape().drawsShape,
          "shape: a negative binomial's r is drawn");
    checkShapeMatchesAccessors(sampler, "negative binomial");
    ext_rng_destroy(rng);
  }

  {
    ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(rng, 8123);
    const std::int8_t directions[ShapeFixture::p] = {1, 0, 0, -1};
    SamplerOptions options;
    options.numTrees = 8;
    options.monotoneDirections = directions;
    options.monotonePrior = 1;  // joint, off the default
    Sampler<MonotoneConstantGaussianLeaf> sampler(
      fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
      nullptr, nullptr, ResponseFamily::gaussian, 1.0, 3.0,
      0.37804942330213542, options, &rng);
    SamplerShape shape = sampler.shape();
    check(shape.monotoneDirections != nullptr &&
            std::equal(directions, directions + ShapeFixture::p,
                       shape.monotoneDirections) &&
            shape.monotonePrior == 1,
          "shape: a monotone leaf's directions and prior");
    checkShapeMatchesAccessors(sampler, "monotone leaf");
    ext_rng_destroy(rng);
  }
  printf("ok: shape matches the accessors, ordinal, heteroscedastic, negative "
         "binomial and monotone\n");
}

// BCF: two forests, and the one path whose recorded test fits are undefined.
void testBCF(ShapeFixture& fixture) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 8130);

  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = 10;
  spec.tau.numTrees = 5;
  spec.z = fixture.z.data();

  Sampler<ConstantGaussianLeaf> sampler(
    fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
    nullptr, nullptr, 1.0, 3.0, 0.37804942330213542, options, spec, &rng);

  SamplerShape shape = sampler.shape();
  check(shape.numForests == 2, "shape: bcf carries two forests");
  check(!shape.testFitsAreDefined, "shape: bcf test fits are undefined");
  // The condition the R bridge's and the flat C API's shared test-surface
  // guard fires on, spelled here because the guard itself lives in the bridge
  // and cannot link into this build. Positive half.
  check(shape.numForests >= 2 && !shape.testFitsAreDefined,
        "shape: bcf meets the test-surface refusal condition");
  check(shape.numTrees == spec.mu.numTrees,
        "shape: bcf numTrees addresses the prognostic forest");
  check(shape.numReportedLocations == 1, "shape: bcf reports one location");
  // the varcount axis, asserted against the sampler's OWN forest count rather
  // than a literal two: every forest records its own splits, so a K-forest
  // amplitude model widens this channel exactly as multinomial does while its
  // location count stays one - the two axes are keyed separately
  check(shape.numVariableCountForests == shape.numForests,
        "shape: bcf counts variables over every forest");
  check(shape.supportsForestWeights,
        "shape: bcf admits a per-forest weight");
  // the counts probe is a capability, not a forest count: bcf carries two
  // forests and a gaussian response, so it must NOT answer the counts channel
  check(!shape.supportsCountsMutation,
        "shape: bcf owns no count response despite two forests");
  checkShapeMatchesAccessors(sampler, "bcf, before run");

  runBriefly(sampler, 0);
  checkShapeMatchesAccessors(sampler, "bcf, after run");

  ext_rng_destroy(rng);
  printf("ok: shape matches the accessors, bcf\n");
}

// The LEGACY varcount contract on a multi-forest sampler (FB19 legs (i) and
// (ii)): a caller that declares no forest count - the flat C API, whose
// dbarts_results has no field for one, and an embedded callback loop - must get
// exactly the single prognostic slab per sample its buffer is sized for. The
// buffer here is a std::vector, so it is malloc'd, redzoned and container-
// annotated: a storeSample that took the count from the COMBINER instead would
// write two slabs per sample into it and abort under ASAN, which is what makes
// this the overflow detector rather than the capi test (whose R_alloc block is
// served from R's small-vector pages).
void testBCFLegacyVarcount(ShapeFixture& fixture) {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 8150);

  SamplerOptions options;
  AmplitudeSpec spec;
  spec.mu.numTrees = 10;
  spec.tau.numTrees = 5;
  spec.z = fixture.z.data();

  Sampler<ConstantGaussianLeaf> sampler(
    fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
    nullptr, nullptr, 1.0, 3.0, 0.37804942330213542, options, spec, &rng);

  const size_t p = ShapeFixture::p, numSamples = 4;
  // sized for ONE forest, exactly as consumer.c sizes its own
  std::vector<std::uint32_t> variableCounts(p * numSamples);
  std::vector<double> sigma(numSamples);

  Results results;
  results.sigma = sigma.data();
  results.variableCounts = variableCounts.data();
  // numVariableCountForests deliberately left at its default 1
  sampler.run(5, numSamples, results);

  // leg (i): the bytes are the prognostic forest's. storeSample is a sweep's
  // final act, so the trees are unchanged since it wrote the last sample's
  // slab and the live read is the oracle for it.
  std::vector<std::uint32_t> liveCounts(p);
  sampler.forestVariableCounts(0, 0, liveCounts.data());
  bool prognostic = true;
  for (size_t j = 0; j < p; ++j)
    prognostic &= variableCounts[(numSamples - 1) * p + j] == liveCounts[j];
  check(prognostic,
        "shape: a caller declaring one forest gets the prognostic forest's "
        "varcount");
  // and it is NOT the treatment forest's, so the assertion above could fail
  std::vector<std::uint32_t> treatmentCounts(p);
  sampler.forestVariableCounts(0, 1, treatmentCounts.data());
  check(liveCounts != treatmentCounts,
        "shape: the two forests' varcounts differ, so the slab identifies one");

  ext_rng_destroy(rng);

  // leg (ii): the reported count never exceeds the chain's own forest count.
  // AmplitudeForestCombiner rounds ITS count up to two, so a one-forest spec is
  // the construction where an unclamped report would name a forest the chain
  // has not got and storeSample would read past forests_.
  ext_rng* rngOne = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rngOne, 8151);
  AmplitudeSpec oneForest;
  oneForest.forests.resize(1);
  oneForest.forests[0].forest.numTrees = 10;
  Sampler<ConstantGaussianLeaf> single(
    fixture.x.data(), fixture.y.data(), ShapeFixture::n, ShapeFixture::p,
    nullptr, nullptr, 1.0, 3.0, 0.37804942330213542, options, oneForest,
    &rngOne);
  SamplerShape oneShape = single.shape();
  check(oneShape.numForests == 1, "shape: a one-forest amplitude spec builds one forest");
  check(oneShape.numVariableCountForests <= oneShape.numForests,
        "shape: the reported varcount forest count never exceeds the chain's");
  ext_rng_destroy(rngOne);

  printf("ok: the legacy single-slab varcount contract holds on a bcf sampler\n");
}

// Multinomial: the only path that widens the reported-LOCATION channel past 1.
// The variable-count-forest channel widens on every multi-forest coupling, bcf
// included (above); the two axes are keyed separately, which is why this
// coupling can carry K of each while bcf carries K forests and one location.
void testMultinomial(ShapeFixture& fixture) {
  const size_t K = 3;
  std::vector<int> counts(ShapeFixture::n * K, 0), trials(ShapeFixture::n, 1);
  for (size_t i = 0; i < ShapeFixture::n; ++i)
    counts[i + (i % K) * ShapeFixture::n] = 1;

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 8140);

  SamplerOptions options;
  options.numTrees = 10;
  MultinomialSpec spec;
  spec.numCategories = K;
  spec.counts = counts.data();
  spec.trials = trials.data();
  spec.forest.numTrees = 10;

  Sampler<ConstantGaussianLeaf> sampler(fixture.x.data(), ShapeFixture::n,
                                             ShapeFixture::p, options, spec,
                                             &rng);

  SamplerShape shape = sampler.shape();
  check(shape.numForests == K, "shape: multinomial carries K forests");
  check(shape.numReportedLocations == K,
        "shape: multinomial reports K locations");
  check(shape.numVariableCountForests == K,
        "shape: multinomial counts variables over K forests");
  check(shape.testFitsAreDefined,
        "shape: multinomial test fits are defined");
  // The negative half of the condition asserted for bcf above: a multi-forest
  // model whose test blend IS defined passes the refusal, which is why the
  // guard tests testFitsAreDefined and not the forest count - a numForests
  // test alone would refuse this sampler's whole test surface.
  check(!(shape.numForests >= 2 && !shape.testFitsAreDefined),
        "shape: multinomial escapes the test-surface refusal condition");
  check(!shape.supportsForestWeights,
        "shape: multinomial admits no per-forest weight despite K forests");
  check(shape.responseKind == ResponseKind::multinomial,
        "shape: multinomial is a kind of its own");
  // the counts channel's capability probe, and the pair the bridge reads with
  // it: K comes off numReportedLocations rather than a field of its own
  check(shape.supportsCountsMutation,
        "shape: multinomial owns a replaceable count response");
  check(!shape.supportsResponseMutation,
        "shape: multinomial's counts channel is not the response conduit");
  check(shape.numReportedLocations == K,
        "shape: the counts channel reads K off numReportedLocations");
  checkShapeMatchesAccessors(sampler, "multinomial, before run");

  runBriefly(sampler, 0);
  checkShapeMatchesAccessors(sampler, "multinomial, after run");

  ext_rng_destroy(rng);
  printf("ok: shape matches the accessors, multinomial\n");
}

}  // namespace

void runShapeTests(ext_rng*) {
  // SamplerShape rides Rf_error's longjmp in every bridge entry point, so an
  // owning field would leak on each error path. facade.hpp asserts this too;
  // repeat it here so a test build catches a regression on its own.
  static_assert(std::is_trivially_destructible<SamplerShape>::value,
                "SamplerShape must not own storage");

  ShapeFixture fixture;
  testConstantGaussian(fixture);
  testLeafCovariateSamplers(fixture);
  testResponseSurfaces(fixture);
  testBCF(fixture);
  testBCFLegacyVarcount(fixture);
  testMultinomial(fixture);
}
