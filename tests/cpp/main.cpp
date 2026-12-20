// Component and smoke tests for bartcore against independently coded
// reference math. Exit code 0 on success.
//
// Usage: test_bartcore [seed-count] [suite]
//   seed-count  an integer: the mutation fuzzer's seed count (default 3)
//   suite       a name prefix (nmath, data, tree, scan, grow, moves,
//               interaction, model, sampler, shape, facade, state, ensemble,
//               monotone, level, alloc, frequency, pgdensity, pgdraw, pgstep,
//               pgfreed, pgrows, sweep, marks, fuzz)
//               selecting only that suite, or a slow suite's full name
//               (slow-pgsmall, slow-pgcapped, slow-pgband), which runs only
//               when named; both arguments may appear in either order

#include "common.hpp"

#include <R_ext/Arith.h>

namespace {

bool isNumeric(const char* arg, long* value) {
  char* end = nullptr;
  *value = std::strtol(arg, &end, 10);
  return end != arg && *end == '\0';
}

bool suiteSelected(const char* filter, const char* suite) {
  if (filter == nullptr) return true;
  size_t len = std::strlen(filter);
  return len > 0 && std::strncmp(filter, suite, len) == 0;
}

// A slow suite runs only when its full name is given.
bool slowSuiteSelected(const char* filter, const char* suite) {
  return filter != nullptr && std::strcmp(filter, suite) == 0;
}

}  // namespace

int main(int argc, char** argv) {
  // libR's math reads these and only R's startup sets them: a quantile that
  // reaches them (the chi-square's) reads 0 in a process that is not R
  R_PosInf = HUGE_VAL;
  R_NegInf = -HUGE_VAL;
  R_NaN = std::numeric_limits<double>::quiet_NaN();
  // line-buffered stdout: a check that crashes the process (a bad index, a
  // stale map) otherwise takes the buffered "ok:" and "FAIL:" lines with it,
  // leaving a red CI job that names nothing.
  std::setvbuf(stdout, nullptr, _IOLBF, 0);

  misc_simd_init();

  int numFuzzSeeds = 3;
  const char* filter = nullptr;
  for (int i = 1; i < argc; ++i) {
    long value;
    if (isNumeric(argv[i], &value)) numFuzzSeeds = static_cast<int>(value);
    else filter = argv[i];
  }
  if (numFuzzSeeds < 1) numFuzzSeeds = 1;

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  if (rng == NULL || ext_rng_setSeed(rng, 42) != 0) {
    printf("FAIL: could not create rng\n");
    return 1;
  }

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
  if (suiteSelected(filter, "facade")) runFacadeTests();
  if (suiteSelected(filter, "capi")) runCapiTests();
  if (suiteSelected(filter, "state")) runStateTests(rng);
  // takes no shared rng and restores rngState, so it can sit anywhere here
  // without moving a downstream suite's draws
  if (suiteSelected(filter, "ensemble")) runEnsembleTests();
  // likewise: its own rng, and it restores rngState
  if (suiteSelected(filter, "monotone")) runMonotoneTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "level")) runLevelShiftTests();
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
  if (slowSuiteSelected(filter, "slow-pgsmall")) runPgfreedSmallShapeTests();
  if (slowSuiteSelected(filter, "slow-pgcapped")) runPgfreedCappedTests();
  if (slowSuiteSelected(filter, "slow-pgband")) runPgfreedBandTests();
  // its own rngs, and it restores rngState
  if (suiteSelected(filter, "sweep")) runSweepCheckTests();
  // its own rngs, and draws nothing from rngState
  if (suiteSelected(filter, "marks")) runMarksTests();
  // it restores rngState
  if (suiteSelected(filter, "rowpass")) runRowPassTests();

  ext_rng_destroy(rng);

  if (suiteSelected(filter, "fuzz")) runFuzzTests(numFuzzSeeds);

  if (failures > 0) {
    printf("%d failure(s)\n", failures);
    return 1;
  }
  printf("all tests passed\n");
  return 0;
}
