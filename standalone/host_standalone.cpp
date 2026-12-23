// host.hpp for a build without R, compiled in place of src/host_r.cpp: no jump
// to catch, no interrupt to poll for, and the warnings a line each on standard
// output, as io_standalone.c prints every other. A binding for another language
// writes its own in its place.

#include "host.hpp"

#include <cstdint> // uint64_t
#include <cstdlib> // abort

#include <external/io.h> // ext_issueWarning
#include <misc/simd.h>   // misc_simd_init

#include "bridge_core.hpp"

// The support library's vector routines are null until this chooses them. The R
// package does it as R loads it; here it is done before main, a caller having
// only dbarts.h.
namespace {
const bool routinesAreChosen = (misc_simd_init(), true);
}

// nothing here throws a PendingJump, so no caller holds one to resume
void bartcore_host::resumeJump(void*) { std::abort(); }

void bartcore_host::callProtected(void (*call)(void*), void* data) {
  call(data);
}

bool bartcore_host::userInterrupted() { return false; }

const char* bartcore_host::pollError() { return nullptr; }

void bartcore_host::warnAfterRun(dbarts_sampler_t& sampler) {
  bartcore::SlowCountTally tally;
  if (bartcore_bridge::slowCountWarningDue(sampler, tally))
    ext_issueWarning("%zu monotone leaf-order count%s took more than about a "
                     "second (the slowest %.1f seconds, over %zu leaves); more "
                     "trees keep each tree small and its count quick",
                     tally.slowCounts, tally.slowCounts == 1 ? "" : "s",
                     tally.slowestSeconds, tally.slowestLeaves);
  bartcore::KDivergenceReport report;
  if (bartcore_bridge::kDivergenceWarningDue(sampler, report))
    ext_issueWarning("k grew without bound in %zu of %zu chains, the first of "
                     "them chain %zu: a sweep whose leaf values are all 0 "
                     "leaves k no finite value under a prior of infinite scale",
                     report.chains.size(), sampler.sampler->shape().numChains,
                     report.chains[0] + 1);
  std::uint64_t closeCalls = 0;
  if (bartcore_bridge::closeCallWarningDue(sampler, closeCalls))
    ext_issueWarning("%llu random draw%s kept the previous value because of "
                     "rounding error; this is rare and has a negligible effect "
                     "on the fit",
                     static_cast<unsigned long long>(closeCalls),
                     closeCalls == 1 ? "" : "s");
}
