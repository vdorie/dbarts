// The R package's half of host.hpp, with R's conditions and warnings beside it:
// everything the flat C API needs of R, so that C_interface.cpp names nothing
// of R's.

#include "host.hpp"

#include <atomic>  // atomic
#include <chrono>  // steady_clock
#include <cstddef> // size_t
#include <cstdint> // uint64_t
#include <cstdio>  // snprintf
#include <thread>  // this_thread

#include <external/Rinternals.h> // SEXP, R_UnwindProtect, Rf_error

#include <R_ext/Utils.h> // R_CheckUserInterrupt

#include <dbarts/dbarts.h>

#include "bridge_core.hpp"
#include "captured_error.hpp"
#include "R_interface_bartcore_common.hpp"
#include "R_interface_exceptions.hpp" // raiseFailure

namespace {

using bartcore_bridge::CapturedError;

/// Evaluates \p call in the dbarts namespace. Takes it unprotected, so it can
/// be the call just built.
void callNamespace(SEXP call) {
  PROTECT(call);
  SEXP name = PROTECT(Rf_mkString("dbarts"));
  SEXP ns = PROTECT(R_FindNamespace(name));
  Rf_eval(call, ns);
  UNPROTECT(3);
}

/// The process's one unwind continuation, created and preserved on first use.
/// R fills it on the jump and R_ContinueUnwind consumes it immediately, and
/// only the thread that entered a run ever installs the protection, so one
/// token serves every entrance without per-call allocation or protection-stack
/// bookkeeping.
SEXP unwindContinuation() {
  static SEXP token = []() -> SEXP {
    SEXP made = R_MakeUnwindCont();
    R_PreserveObject(made);
    return made;
  }();
  return token;
}

/// What the last poll's jump was: an interrupt, or an error R raised from the
/// same check (a time limit), whose message is kept to be raised as an error.
struct PollOutcome {
  bool jumped = false;
  bool isError = false;
  char message[512];
};
PollOutcome lastPoll;

/// The thread R runs on, the one that loaded this library.
const std::thread::id mainThread = std::this_thread::get_id();

// R_CheckUserInterrupt longjmps when an interrupt is pending; running it
// through R_ToplevelExec catches that jump so the sampler can join its worker
// threads before the interrupt is raised (a bare longjmp would strand them).
// R_ToplevelExec returns FALSE when the wrapped call jumped; the check runs
// under R_tryCatch inside it, so an interrupt or an error (a time limit)
// reaches an exiting handler before R's top-level processing of either.
SEXP pollBody(void*) { R_CheckUserInterrupt(); return R_NilValue; }
SEXP pollHandler(SEXP cond, void*) {
  lastPoll.jumped = true;
  lastPoll.isError = !Rf_inherits(cond, "interrupt");
  if (lastPoll.isError) {
    // the fallback stands if the message cannot be had
    std::snprintf(lastPoll.message, sizeof lastPoll.message, "%s",
                  "error raised while polling for an interrupt");
    SEXP call = PROTECT(Rf_lang2(Rf_install("conditionMessage"), cond));
    SEXP msg = PROTECT(Rf_eval(call, R_BaseEnv));
    std::snprintf(lastPoll.message, sizeof lastPoll.message, "%s",
                  CHAR(STRING_ELT(msg, 0)));
    UNPROTECT(2);
  }
  return R_NilValue;
}
void checkInterrupt(void*) {
  SEXP conds = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(conds, 0, Rf_mkChar("interrupt"));
  SET_STRING_ELT(conds, 1, Rf_mkChar("error"));
  R_tryCatch(pollBody, nullptr, conds, pollHandler, nullptr, nullptr, nullptr);
  UNPROTECT(1);
}

/// Raises R's interrupt condition (bartcore_bridge::raiseInterrupt).
[[noreturn]] void signalInterrupt() {
  callNamespace(Rf_lang1(Rf_install("signalInterrupt")));
  Rf_error("sampler run interrupted");
}

} // namespace

void bartcore_host::resumeJump(void* token) {
  R_ContinueUnwind(static_cast<SEXP>(token));
}

// Costs one setjmp per call and allocates nothing, which is why a run asks for
// it only where a callback is registered and the call is on the run's own
// thread.
void bartcore_host::callProtected(void (*call)(void*), void* data) {
  struct Frame {
    void (*call)(void*);
    void* data;
  } frame{call, data};
  R_UnwindProtect(
    [](void* p) -> SEXP {
      const Frame& held = *static_cast<const Frame*>(p);
      held.call(held.data);
      return R_NilValue;
    }, &frame,
    [](void*, Rboolean jumped) {
      if (jumped) throw PendingJump{unwindContinuation()};
    }, nullptr,
    unwindContinuation());
}

bool bartcore_host::userInterrupted() {
  // the check is for R's own thread to make, and a flat entry may be called on
  // another
  if (std::this_thread::get_id() != mainThread) return false;
  std::atomic<int>& armedPolls = bartcore_bridge::interruptAfterPolls;
  int armed = armedPolls.load();
  if (armed > 0 && armedPolls.fetch_sub(1) == 1) {
    lastPoll.jumped = true;
    lastPoll.isError = false;
    return true;
  }
  lastPoll.jumped = false;
  lastPoll.isError = false;
  // The check costs as much as a short run, and every run polls before its
  // first sweep, so a loop of short runs checks no more often than one long run
  // does. An interrupt that comes in between is still pending: a later poll
  // takes it, or R itself between two calls of the loop.
  using Clock = std::chrono::steady_clock;
  static Clock::time_point nextCheck{};
  const Clock::time_point now = Clock::now();
  if (now < nextCheck) return false;
  nextCheck = now + std::chrono::milliseconds(50);
  // the exiting handler takes an interrupt or an error before R's top-level
  // processing of either; R_ToplevelExec contains any other jump, among them
  // one out of the handler itself, which leaves what the handler recorded
  if (R_ToplevelExec(checkInterrupt, nullptr) == FALSE) lastPoll.jumped = true;
  return lastPoll.jumped;
}

const char* bartcore_host::pollError() {
  return lastPoll.isError ? lastPoll.message : nullptr;
}

// R's own classed warnings, of the sentences and fields the R run's have, each
// evaluated with nothing of the library's live.
void bartcore_host::warnAfterRun(dbarts_sampler_t& sampler) {
  bartcore::SlowCountTally tally;
  if (bartcore_bridge::slowCountWarningDue(sampler, tally)) {
    SEXP carrier = PROTECT(Rf_allocVector(VECSXP, 0));
    bartcore_bridge::attachSlowCountTally(carrier, tally);
    callNamespace(Rf_lang2(Rf_install("warnOnSlowCount"), carrier));
    UNPROTECT(1);
  }
  SEXP diverged = PROTECT(Rf_allocVector(VECSXP, 0));
  if (bartcore_bridge::attachKDivergence(diverged, sampler))
    callNamespace(Rf_lang2(Rf_install("warnOnKDivergence"), diverged));
  UNPROTECT(1);
  std::uint64_t closeCalls = 0;
  if (bartcore_bridge::closeCallWarningDue(sampler, closeCalls)) {
    SEXP carrier = PROTECT(Rf_allocVector(VECSXP, 0));
    bartcore_bridge::attachCloseCalls(carrier, closeCalls);
    callNamespace(Rf_lang2(Rf_install("warnOnCloseCalls"), carrier));
    UNPROTECT(1);
  }
}

namespace bartcore_bridge {

std::atomic<int> interruptAfterPolls{0};

[[noreturn]] void raiseFailure(const CapturedError& error) {
  if (error.status == DBARTS_INTERRUPTED && !error.pollError) signalInterrupt();
  Rf_error("%s", error.message);
}

[[noreturn]] void raiseInterrupt() {
  if (const char* message = bartcore_host::pollError())
    Rf_error("%s", message);
  signalInterrupt();
}

void attachCloseCalls(SEXP target, std::uint64_t closeCalls) {
  if (closeCalls == 0) return;
  SEXP closeCallsExpr =
    PROTECT(Rf_ScalarReal(static_cast<double>(closeCalls)));
  Rf_setAttrib(target, Rf_install("close.calls"), closeCallsExpr);
  UNPROTECT(1);
}

void attachSlowCountTally(SEXP target, const bartcore::SlowCountTally& tally) {
  if (tally.slowCounts == 0) return;
  SEXP tallyExpr = PROTECT(Rf_allocVector(REALSXP, 4));
  REAL(tallyExpr)[0] = static_cast<double>(tally.slowCounts);
  REAL(tallyExpr)[1] = tally.slowestSeconds;
  REAL(tallyExpr)[2] = static_cast<double>(tally.slowestLeaves);
  REAL(tallyExpr)[3] = static_cast<double>(tally.slowestDownSets);
  SEXP tallyNames = PROTECT(Rf_allocVector(STRSXP, 4));
  SET_STRING_ELT(tallyNames, 0, Rf_mkChar("counts"));
  SET_STRING_ELT(tallyNames, 1, Rf_mkChar("slowest.seconds"));
  SET_STRING_ELT(tallyNames, 2, Rf_mkChar("slowest.leaves"));
  SET_STRING_ELT(tallyNames, 3, Rf_mkChar("slowest.down.sets"));
  Rf_setAttrib(tallyExpr, R_NamesSymbol, tallyNames);
  Rf_setAttrib(target, Rf_install("slow.count"), tallyExpr);
  UNPROTECT(2);
}

bool attachKDivergence(SEXP target, BartcoreHolder& holder) {
  bartcore::KDivergenceReport report;
  if (!kDivergenceWarningDue(holder, report)) return false;
  SEXP info = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
  Rf_setAttrib(info, R_NamesSymbol, names);
  SET_STRING_ELT(names, 0, Rf_mkChar("chains"));
  SET_STRING_ELT(names, 1, Rf_mkChar("n.chains"));
  SET_STRING_ELT(names, 2, Rf_mkChar("df"));
  SEXP chains = PROTECT(
    Rf_allocVector(INTSXP, static_cast<R_xlen_t>(report.numChains)));
  SET_VECTOR_ELT(info, 0, chains);
  const std::size_t numChains = holder.sampler->shape().numChains;
  for (std::size_t c = report.firstChain, i = 0; c < numChains; ++c)
    if (holder.sampler->kDiverged(c))
      INTEGER(chains)[i++] = static_cast<int>(c + 1);
  SET_VECTOR_ELT(info, 1, Rf_ScalarInteger(static_cast<int>(numChains)));
  SET_VECTOR_ELT(info, 2, Rf_ScalarReal(report.degreesOfFreedom));
  Rf_setAttrib(target, Rf_install("k.diverged"), info);
  UNPROTECT(3);
  return true;
}

namespace {
SEXP nonFiniteSweepInfo(const CapturedError& error) {
  SEXP info = PROTECT(Rf_allocVector(VECSXP, 5));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 5));
  Rf_setAttrib(info, R_NamesSymbol, names);
  const char* const fields[] = {"message", "chain", "sweep", "grow",
                                "quantity"};
  for (int i = 0; i < 5; ++i) SET_STRING_ELT(names, i, Rf_mkChar(fields[i]));
  SET_VECTOR_ELT(info, 0, Rf_mkString(error.message));
  SET_VECTOR_ELT(info, 1,
                 Rf_ScalarInteger(static_cast<int>(error.chainIndex + 1)));
  // a count of sweeps, which no int bounds
  SET_VECTOR_ELT(info, 2, Rf_ScalarReal(static_cast<double>(error.sweep)));
  SET_VECTOR_ELT(info, 3, Rf_ScalarLogical(error.grow ? TRUE : FALSE));
  SET_VECTOR_ELT(info, 4,
                 Rf_mkString(bartcore::nonFiniteQuantityName(error.quantity)));
  UNPROTECT(2);
  return info;
}
} // namespace

SEXP nonFiniteSweepCarrier(const CapturedError& error) {
  SEXP carrier = PROTECT(Rf_allocVector(VECSXP, 0));
  // protected before the symbol is installed, which can allocate
  SEXP info = PROTECT(nonFiniteSweepInfo(error));
  Rf_setAttrib(carrier, Rf_install("nonfinite.sweep"), info);
  UNPROTECT(2);
  return carrier;
}

void raiseNonFiniteSweep(const CapturedError& error) {
  SEXP info = PROTECT(nonFiniteSweepInfo(error));
  callNamespace(Rf_lang2(Rf_install("stopNonFiniteSweep"), info));
  // stopNonFiniteSweep does not return
  Rf_error("%s", error.message);
}

} // namespace bartcore_bridge

extern "C" {

// The entries of DBARTS_C_API_R_LIST are this unit's own: the prototype view
// declares none, since only a build with R has them.
#define DBARTS_R_ENTRY_PROTOTYPE(ret, name, params, args) ret name params;
DBARTS_C_API_R_LIST(DBARTS_R_ENTRY_PROTOTYPE)
#undef DBARTS_R_ENTRY_PROTOTYPE

// The thread's record belongs to the last failure on it, so it is read only
// where that is the status being raised; any other is raised in the status's
// words.
void dbarts_R_raiseStatus(dbarts_status status) {
  const CapturedError& failure = bartcore_bridge::lastFailure();
  const bool recorded = failure.status == status;
  if (recorded && status == DBARTS_NOT_FINITE)
    bartcore_bridge::raiseNonFiniteSweep(failure);
  if (recorded && failure.message[0] != '\0')
    bartcore_bridge::raiseFailure(failure);
  if (status == DBARTS_INTERRUPTED) signalInterrupt();
  Rf_error("%s", dbarts_statusString(status));
}

} // extern "C"
