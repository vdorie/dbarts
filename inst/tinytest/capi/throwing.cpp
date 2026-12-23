// A C++ consumer of dbarts.h, compiled by test-capi.R with R CMD SHLIB against
// the installed headers. Its sweep hook and draw callback throw, which dbarts
// catches at the call, on the calling thread and on a worker, and reports as
// DBARTS_CALLBACK_FAILED with the exception's what(). Both libraries share one
// C++ runtime here, which the catch needs and the header does not promise. It
// also hands a C draw callback to bart() and $run as a compiled fit callback.

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#define DBARTS_USE_STUBS
#include <dbarts/dbarts.h>

#include <stdexcept>

namespace {

// the last chain throws at its third sweep, or at its second draw
int throwingSweep(void* context, dbarts_chain_view* view, size_t sweepIndex,
                  int) {
  size_t last = *static_cast<size_t*>(context) - 1;
  if (view->chainIndex == last && sweepIndex == 2)
    throw std::runtime_error("the sweep hook threw");
  return 0;
}

int throwingDraw(void* context, const dbarts_draw* draw) {
  size_t last = *static_cast<size_t*>(context) - 1;
  if (draw->chainIndex == last && draw->drawIndex == 1)
    throw std::runtime_error("the draw callback threw");
  return 0;
}

size_t numChains = 0;

/// A C draw callback and its context, called by a fit callback.
struct DrawAdapter {
  dbarts_draw_callback function;
  void* context;
};

int adaptDraw(const dbarts_draw& draw, dbarts_draw_result& result) {
  const DrawAdapter* adapter = static_cast<const DrawAdapter*>(result.context);
  return adapter->function(adapter->context, &draw);
}

void freeDrawAdapter(SEXP adapterExpr) {
  delete static_cast<DrawAdapter*>(R_ExternalPtrAddr(adapterExpr));
  R_ClearExternalPtr(adapterExpr);
}

}  // namespace

// a compiled fit callback that calls the C draw callback at functionExpr, an
// R_MakeExternalPtrFn pointer, with the context at contextExpr; the pointer
// holds the context's external pointer, so the context lives as long as it
extern "C" SEXP throwing_adapt(SEXP functionExpr, SEXP contextExpr) {
  DrawAdapter* adapter = new DrawAdapter{
    reinterpret_cast<dbarts_draw_callback>(R_ExternalPtrAddrFn(functionExpr)),
    R_ExternalPtrAddr(contextExpr)};
  SEXP adapterExpr = PROTECT(R_MakeExternalPtr(adapter, R_NilValue, contextExpr));
  R_RegisterCFinalizer(adapterExpr, &freeDrawAdapter);
  SEXP result = dbarts_makeFitCallbackPointer(&adaptDraw, adapterExpr);
  UNPROTECT(1);
  return result;
}

// which: 1 registers the throwing sweep hook, 2 the throwing draw callback,
// 0 clears both
extern "C" SEXP throwing_register(SEXP ptrExpr, SEXP whichExpr) {
  dbarts_sampler* sampler =
    static_cast<dbarts_sampler*>(R_ExternalPtrAddr(ptrExpr));
  int which = Rf_asInteger(whichExpr);
  dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
  DBARTS_R_CHECK(dbarts_sampler_getInfo(sampler, &info));
  numChains = info.numChains;
  DBARTS_R_CHECK(
    dbarts_sampler_setSweepHook(sampler, which == 1 ? &throwingSweep : nullptr,
                                &numChains));
  DBARTS_R_CHECK(
    dbarts_sampler_setDrawCallback(sampler,
                                   which == 2 ? &throwingDraw : nullptr,
                                   &numChains, DBARTS_DRAW_ALL));
  return R_NilValue;
}

extern "C" SEXP throwing_run(SEXP ptrExpr, SEXP numSamplesExpr) {
  DBARTS_R_CHECK(
    dbarts_sampler_run(static_cast<dbarts_sampler*>(R_ExternalPtrAddr(ptrExpr)),
                       0, static_cast<size_t>(Rf_asInteger(numSamplesExpr)),
                       nullptr));
  return R_NilValue;
}
