// Component and smoke tests for bartcore against independently coded
// reference math. Exit code 0 on success.
//
// Usage: test_bartcore [seed-count] [suite]...
//   seed-count  an integer: the mutation fuzzer's seed count (default 3)
//   suite       a suite's name, that of its file test_<suite>.cpp, or the start
//               of one, selecting only the suites it fits; or a slow suite's
//               full name, which runs only when named. Several names run their
//               suites in main()'s order. A name no suite has exits 2 and lists
//               them. The arguments come in any order.
//
// test_cells.cpp is a program of its own: test_bartcore cells runs it.

#include "common.hpp"

namespace {

bool isNumeric(const char* arg, long* value) {
  char* end = nullptr;
  *value = std::strtol(arg, &end, 10);
  return end != arg && *end == '\0';
}

// A name given on the command line, and whether it fit a suite.
struct Name {
  const char* text;
  bool used = false;
};
using Filter = std::vector<Name>;

// The suites main() has asked about.
std::string suiteNames;

bool suiteSelected(Filter& filter, const char* suite) {
  suiteNames.append(" ").append(suite);
  bool selected = filter.empty();
  for (Name& name : filter) {
    size_t len = std::strlen(name.text);
    if (len > 0 && std::strncmp(name.text, suite, len) == 0)
      name.used = selected = true;
  }
  return selected;
}

// A slow suite runs only when its full name is given.
bool slowSuiteSelected(Filter& filter, const char* suite) {
  suiteNames.append(" ").append(suite);
  bool selected = false;
  for (Name& name : filter)
    if (std::strcmp(name.text, suite) == 0) name.used = selected = true;
  return selected;
}

}  // namespace

int main(int argc, char** argv) {
  readyTestProcess();

  int numFuzzSeeds = 3;
  Filter filter;
  for (int i = 1; i < argc; ++i) {
    long value;
    if (isNumeric(argv[i], &value)) numFuzzSeeds = static_cast<int>(value);
    else filter.push_back({argv[i]});
  }
  if (numFuzzSeeds < 1) numFuzzSeeds = 1;

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rng == NULL || ext_rng_setSeed(rng, 42) != 0) {
    printf("FAIL: could not create rng\n");
    return 1;
  }

  // The suites that go on with rng or rngState where an earlier one left them
  // draw other values alone than here: data, tree, scan, grow, moves,
  // interaction, model, sampler, shape, capi, state and fuzz. Those twelve named
  // together draw what they draw here, as each other suite does alone.

  // its own generator; no rng or rngState
  if (suiteSelected(filter, "nmath")) runNmathTests();
  if (suiteSelected(filter, "data")) runDataTests();
  if (suiteSelected(filter, "tree")) runTreeTests(rng);
  if (suiteSelected(filter, "scan")) runScanTests();
  if (suiteSelected(filter, "grow")) runGrowTests(rng);
  if (suiteSelected(filter, "moves")) runMovesTests(rng);
  if (suiteSelected(filter, "interaction")) runInteractionTests(rng);
  if (suiteSelected(filter, "model")) runModelTests(rng);
  if (suiteSelected(filter, "sampler")) runSamplerTests(rng);
  if (suiteSelected(filter, "shape")) runShapeTests(rng);
  if (suiteSelected(filter, "capi")) runCapiTests();
  if (suiteSelected(filter, "bridge_core")) runBridgeCoreTests();
  // its own generators; no rng or rngState
  if (suiteSelected(filter, "dart")) runDartTests();
  // draws nothing
  if (suiteSelected(filter, "fit_draws")) runFitDrawsTests();
  if (suiteSelected(filter, "state")) runStateTests(rng);
  // takes no shared rng and restores rngState, so it can sit anywhere here
  // without moving a downstream suite's draws
  if (suiteSelected(filter, "ensemble")) runEnsembleTests();
  // likewise: its own rng, and it restores rngState
  if (suiteSelected(filter, "monotone")) runMonotoneTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "capabilities")) runCapabilitiesTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "level_shift")) runLevelShiftTests();
  // own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "alloc")) runAllocTests();
  // its own rngs, and it restores rngState
  if (suiteSelected(filter, "frequency")) runFrequencyTests();
  // its own rng; draws nothing from rngState
  if (suiteSelected(filter, "pgdensity")) runPgdensityTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "pgdraw")) runPgdrawTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "pgstep")) runPgstepTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "pgfreed")) runPgfreedTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "pgrows")) runPgrowsTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "pgunit")) runPgunitTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "exponential")) runExponentialTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "normal")) runNormalTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "gammarows")) runGammarowsTests();
  // its own rngs; draws nothing from rngState
  if (suiteSelected(filter, "gammablock")) runGammablockTests();
  if (slowSuiteSelected(filter, "slow-pgsmall")) runPgfreedSmallShapeTests();
  if (slowSuiteSelected(filter, "slow-pgcapped")) runPgfreedCappedTests();
  if (slowSuiteSelected(filter, "slow-pgband")) runPgfreedBandTests();
  // its own rngs, and it restores rngState
  if (suiteSelected(filter, "sweep_check")) runSweepCheckTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "marks")) runMarksTests();
  // it restores rngState
  if (suiteSelected(filter, "rowpass")) runRowPassTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "treefits")) runTreeFitsTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "leafmap")) runLeafMapTests();
  // it restores rngState
  if (suiteSelected(filter, "rowtest")) runRowTestTests();
  // its own generator, and draws nothing from rngState
  if (suiteSelected(filter, "byte_scan")) runByteScanTests();
  // it restores rngState
  if (suiteSelected(filter, "tree_rows")) runTreeRowsTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "response_facts")) runResponseFactsTests();

  ext_rng_destroy(rng);

  if (suiteSelected(filter, "fuzz")) runFuzzTests(numFuzzSeeds);

  for (const Name& name : filter) {
    if (name.used) continue;
    fprintf(stderr, "no such suite: '%s'\nthe suites are:%s\n", name.text,
            suiteNames.c_str());
    return 2;
  }
  if (failures > 0) {
    printf("%d failure(s)\n", failures);
    return 1;
  }
  printf("all tests passed\n");
  return 0;
}
