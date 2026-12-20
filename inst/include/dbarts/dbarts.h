#ifndef DBARTS_DBARTS_H
#define DBARTS_DBARTS_H

/// \file dbarts.h
/// Flat C interface to the dbarts sampler, for packages that drive BART as
/// a conditional model inside a larger sampler (LinkingTo: dbarts).
///
/// LinkingTo compiles a consumer against this header, but does not load
/// dbarts at runtime: R loads a package's declared dependencies from its
/// NAMESPACE file's import directives, not from DESCRIPTION's Imports field,
/// and R_GetCCallable (what the stubs below call on first use) can only find
/// an entry point in a package whose shared object is already loaded. A
/// consumer must therefore also carry an importFrom(dbarts, ...) or
/// import(dbarts) directive in its own NAMESPACE - Imports: dbarts alone
/// compiles clean and then fails at load time with "function
/// 'dbarts_apiHash' not provided by package 'dbarts'" (or any other stub, on
/// first call), naming neither the missing directive nor the cure.
///
/// Every function is registered with R_RegisterCCallable under its own name.
/// A consumer has two ways to reach an entry point. It can look each one up by
/// hand with R_GetCCallable("dbarts", "<name>") and cast the DL_FUNC to the
/// matching signature, or - the supported path - it can define DBARTS_USE_STUBS
/// before including this header, which replaces the prototypes below with
/// same-name static inline stubs that resolve and cache the pointer on first
/// call. The stubs are generated from DBARTS_C_API_LIST, the single source of
/// truth for the surface, so a rebuild always re-derives the consumer's call
/// types from this header and a stale hand-rolled signature cannot drift.
///
/// The version is two components: check dbarts_apiMajorVersion() ==
/// DBARTS_C_API_MAJOR && dbarts_apiMinorVersion() >= DBARTS_C_API_MINOR at load
/// time (major = incompatible change, minor = additive). The DBARTS_USE_STUBS
/// stubs enforce exactly this handshake on first use of any entry point.
/// dbarts_apiHash() adds an exact ABI token beside it, for a consumer that
/// wants lockstep rather than compatibility; the stubs check it too, but only
/// when the consumer defines DBARTS_REQUIRE_EXACT_ABI before including this
/// header. The interface only ever grows: names and
/// signatures below are stable and function additions arrive under new names (a
/// minor bump), while dbarts_results grows in place by appending fields - its
/// leading structSize keeps callers compiled against an older layout safe, and
/// the caller-filled struct below (dbarts_predictor_source) carries the same
/// leading member for the same reason, in the other direction.
///
/// Contracts common to all entry points:
/// - Validation is deliberately partial: consumers are compiled packages, so
///   what an entry checks is what the engine's invariants or the caller's own
///   buffers depend on - a struct's structSize, a source's declared shape, a
///   non-finite response or offset value, a response value outside its
///   family's support, a categorical code the sampler does not hold, a
///   capability the model does not carry. What is NOT
///   checked is the plain pointer: the sampler handle, an output buffer, and a
///   required input vector are dereferenced as handed, so a null (or
///   destroyed, or short) one crashes rather than raising. The one exception
///   is dbarts_sampler_destroy itself, which is idempotent.
/// - A non-void return is one of two things, and each entry's own doc says
///   which. A VALUE: the number IS the answer and carries no refusal, which is
///   what the counts, dbarts_sampler_kIsSampled, dbarts_sampler_usesDart,
///   dbarts_sampler_family and the version accessors report - an int here is
///   not a status. Or a CAPABILITY STATUS, whose rule is that 0 means the
///   SAMPLER cannot do this at all - no argument would have worked - and
///   nothing was touched, so a caller driving a sampler it did not build
///   probes the channel instead of unwinding through its own frames.
///   An Rf_error means THIS call is wrong - a value outside a family's
///   support, a source whose declared shape disagrees, a malformed struct, a
///   scale update against a transform the sampler pins - and longjmps through
///   the caller's frames, so call from contexts that are safe to unwind. A
///   DISCARDED capability 0 leaves the sampler unchanged and the run
///   conditioned on what it held before; that answer is a fixed property of
///   the sampler, so test it once at setup rather than every sweep. The two
///   swap entries, dbarts_sampler_setResponse and dbarts_sampler_setOffset,
///   also return DBARTS_SWAP_SCALE_KEPT (dbarts_swap_status), which is a
///   PER-CALL outcome and not a capability: it depends on the vector handed
///   over and on the rows in the likelihood at that call. Every entry with a
///   capability status also returns DBARTS_INVALID_ARGUMENT, negative, from a
///   call made during the sampler's own run (the next bullet), so a caller that
///   may make one tests for a positive value.
/// - DURING A RUN. An entry called on a sampler while that sampler's own run is
///   in flight, as from its sweep hook or draw callback, or from the R closure
///   bartcore_runWithCallback evaluates before each sweep, is refused, on any
///   thread and in every build, whatever its other arguments: what a hook may
///   change it changes through its chain view. An entry with a capability
///   status returns DBARTS_INVALID_ARGUMENT, changing and writing nothing. One
///   without does nothing, a value-returning one answering 0 of its type, and
///   the run raises an R error naming the first such entry once every chain has
///   joined; the run is otherwise the one it would have been. An R error out of
///   a sweep hook, which its contract forbids, leaves an inline run in flight
///   for good: every later entry called on the sampler is refused, and no run
///   is left to raise an error for it. The accessors of the version and token
///   take no sampler and answer always. A stub's first call resolves its entry
///   through R, so it is made on the main R thread, never on a worker.
/// - Where an entry names a forest, forest is the argument after the sampler:
///   a 0-based index over the sampler's own forests, qualifying every argument
///   after it - a tree index list is read against THAT forest's tree count.
///   0 is the only index a single-forest sampler has, and a sampler this
///   header can drive but not describe (a multi-forest one, built from R)
///   states its count nowhere here - except that on multinomial the K forests
///   are the K fitted values per observation, and
///   dbarts_sampler_numVariableCountForests states the count on both
///   multi-forest models. An index past the last forest RAISES on
///   both entries that take one: dbarts_sampler_numTrees, whose size_t value
///   carries no refusal a caller could tell from a legitimate answer, and
///   dbarts_sampler_printTrees, which carries no status channel at all.
/// - The functions that draw (dbarts_sampler_run,
///   dbarts_sampler_sampleTreesFromPrior) draw from the sampler's own
///   per-chain generators, never from R's stream, so they need no
///   GetRNGstate/PutRNGstate bracket; they must be called from the main R
///   thread, as must every entry here. The one exception is a chain view's
///   operations (dbarts_chain_view), which are called from whatever thread
///   runs the sweep hook they are handed to. dbarts_sampler_predict is
///   main-R-thread-only for a separate reason: it is R_alloc-backed
///   internally, and R_alloc is unsafe off that thread.
/// - THE HANDLE. There is no creation entry here: a dbarts_sampler* is the
///   address stored in an R dbartsSampler object's external pointer, which a
///   consumer builds from R and reads with R_ExternalPtrAddr in its own
///   code. dbarts() takes a formula or a matrix, not a model object, so a
///   consumer starting from its own already-built (control, model, data)
///   triple (dbartsSpec() resolves one without constructing a sampler)
///   builds the sampler with methods::new("dbartsSampler", control, model,
///   data) and reads the handle back with that object's $getPointer(). The
///   handle is valid until that R object is
///   garbage collected or REPLACES its pointer, which the object does
///   whenever it re-creates its engine from a stored state, so re-read the
///   handle after any R-side restore and keep the R object reachable for as
///   long as you hold one. Everything this header does not reach - creation,
///   the predictor and weight conduits, the state round trip, tree
///   extraction, the multi-forest surface - is an R method on that same
///   object, and the two views drive one engine.
/// - COPY-ON-SET. dbarts_sampler_setResponse and dbarts_sampler_setOffset
///   COPY into buffers the sampler owns and allocated at creation: the
///   caller's array is free the moment the call returns, and no set here
///   allocates. (Changing the observation count or the test row count is an
///   R-side conduit, and it is the one thing that resizes those buffers.) The
///   copy is what the caller conditions on, so a value changed by writing
///   through the array afterwards is not seen at all - call the setter again.
///   Nothing else here retains a pointer either: dbarts_sampler_predict reads
///   its source and its offset for the call alone.
/// - Matrices are column-major. Result and prediction layouts put samples and
///   then chains in trailing dimensions, after the fitted-value (or
///   split-count) axis.

// The only headers the prototype view needs: no R header is included here, so
// this file's declarations compile as plain C (gcc -std=c99 -pedantic) with no
// R include path. Nothing below names an R type. The stub view alone reaches
// into R, and includes what it needs where it needs it.
#include <stddef.h> // size_t
#include <stdint.h> // uint32_t

/// The C ABI version, two components. major changes are
/// incompatible; minor changes are additive-only. The safe consumer handshake
/// is major-equality with a minor floor:
///   dbarts_apiMajorVersion() == DBARTS_C_API_MAJOR &&
///   dbarts_apiMinorVersion() >= DBARTS_C_API_MINOR
/// The constants become a compatibility contract at the first release: no
/// version of this API has shipped yet, so whatever they read then simply IS
/// the initial contract, and they do not move before it. A consumer may
/// pre-define either to force a mismatch; nothing but a test of the handshake
/// itself has reason to.
#ifndef DBARTS_C_API_MAJOR
#  define DBARTS_C_API_MAJOR 1
#endif
#ifndef DBARTS_C_API_MINOR
#  define DBARTS_C_API_MINOR 0
#endif

/// FNV-1a token over the ABI this header declares, baked here and
/// static_assert'd against a recomputation in dbarts's own C++ build. Any
/// change it covers fails dbarts's compile until this literal is re-baked;
/// that re-bake is the mechanical acknowledgment of an ABI change. Plain hex
/// literal, usable from C.
///
/// It folds, in fixed order: the stringized DBARTS_C_API_LIST signatures
/// (return types, names, parameter lists), the six ABI enums' enumerator names
/// and values, the statuses' words, the value of DBARTS_DRAW_ALL, the
/// stringized signatures of the three callback types and of the chain view's
/// operations, and the LAYOUT of every struct that crosses the ABI -
/// dbarts_results, dbarts_predictor_source, dbarts_draw, dbarts_chain_view,
/// dbarts_draw_result - as
/// the compiler reports it: each struct's size, and each field's name paired
/// with its offset, both in pointer units so the token is one number on every
/// supported platform. dbarts_draw is the exception that rule needs: it is the
/// one struct carrying by-value doubles, whose offset in pointer units is not
/// the same number everywhere, so it folds its FIELD COUNT in place of its size
/// and folds those doubles by name, declaration position and width instead of
/// by offset. So a field appended, removed, reordered or retyped to a different
/// width, a renamed field, and a renumbered or added enumerator all move it.
/// What it still does not see is an in-place type swap of a struct field of the
/// SAME width (double* -> int64_t* under an unchanged name), which moves no
/// offset and no name; that residue is announced to consumers by hand.
///
/// dbarts_apiHash() == DBARTS_C_API_HASH is an OPT-IN exact-ABI check beside
/// the major/minor handshake the stubs always enforce: while the version
/// constants do not move, this token is the only runtime signal that
/// distinguishes a consumer binary built against a different header from one
/// built against this one. A DBARTS_USE_STUBS consumer gets it enforced only
/// when it defines DBARTS_REQUIRE_EXACT_ABI before including this header - the
/// first stub resolution then raises on a mismatch - and one that resolves
/// symbols by hand checks it alongside the major/minor handshake by the same
/// choice.
///
/// It moves on ADDITIVE changes too, since an append moves a struct's size -
/// its field count, for dbarts_draw:
/// after 1.0-0 such an append bumps DBARTS_C_API_MINOR and re-bakes this token
/// together, so a consumer that wants append-COMPATIBILITY gates on
/// major-equality plus a minor floor (plus each struct's structSize contract)
/// and leaves DBARTS_REQUIRE_EXACT_ABI undefined, reserving hash equality for
/// the lockstep EXACTNESS check.
///
/// A consumer may pre-define DBARTS_C_API_HASH to force a mismatch; nothing
/// but a test of the handshake itself has reason to.
#ifndef DBARTS_C_API_HASH
#  define DBARTS_C_API_HASH 0x8a9c14b4c33496fbULL
#endif

#ifdef __cplusplus
extern "C" {
#endif

// ---------------------------------------------------------------------------
// ABI types, shared by both the prototype view and the stub view below. Every
// type that crosses the ABI is defined here, so that the single-source list and
// the compile-time token see the whole surface. Nothing here is an R type: an R
// object reaches the sampler through the R methods on the object the handle
// came from, never through this file.
// ---------------------------------------------------------------------------

/// Opaque sampler handle: the address in an R dbartsSampler object's external
/// pointer, read with R_ExternalPtrAddr (see THE HANDLE above). This header
/// creates none and frees none - dbarts_sampler_destroy releases the engine
/// early, and the R object owns what is left.
typedef struct dbarts_sampler_t dbarts_sampler;

/// Caller-owned, growable output buffers for dbarts_sampler_run. The caller
/// MUST set structSize to sizeof(dbarts_results) as the caller compiled it;
/// the library fills only fields whose end offset falls within structSize,
/// so a caller built against an older (smaller) header is never written
/// past. Fields append monotonically below the marked boundary and never
/// reorder across releases; an append after 1.0-0 bumps DBARTS_C_API_MINOR,
/// while a pre-1.0-0 append extends the initial field set and moves no version
/// constant. REMOVING a field is a pre-1.0-0 action only: the initial field
/// set is still being fixed, so a removal shifts every field below it, shrinks
/// sizeof, re-bakes DBARTS_C_API_HASH and moves no version constant - and the
/// structSize contract does NOT cover it, since a stale caller passes a LARGER
/// structSize and the library then fills the shifted fields at the caller's
/// old offsets. Rebuild every consumer against the new header. After 1.0-0 no
/// field is ever removed. A field is
/// filled only when both present-by-size and non-null: a null member skips
/// that quantity, and a zero or unset structSize makes dbarts_sampler_run error
/// rather than silently produce no output. k requires a k
/// hyperprior (dbarts_sampler_kIsSampled), varprobs a DART tree prior
/// (dbarts_sampler_usesDart), shape a count (nbinom) response, and
/// residualDf a Student-t residual distribution; each is
/// left untouched otherwise. k follows the model as it now stands, so a
/// caller that changes the leaf prior from R re-reads
/// dbarts_sampler_kIsSampled before sizing it. logLikelihood
/// carries the per-draw training-data log-likelihood on every family; aft
/// reports the log density for events and the
/// log survival tail for right-censored observations. It is
/// NaN-filled wherever the combined per-observation location is not visible to
/// the response model to score - any sampler whose forests combine through
/// amplitudes, at any forest count, and the multinomial softmax - and skipping
/// it (null or absent-by-size) elides its computation, except on a run with a
/// draw callback registered for DBARTS_DRAW_LOG_LIKELIHOOD, which receives it
/// for every saved draw.
/// With F = dbarts_sampler_numFittedValuesPerObservation and V =
/// dbarts_sampler_numVariableCountForests, observation (or predictor) varies
/// fastest, then the F (or V) axis, then draw, then chain - R's own array
/// order, so as.vector of the R run's channel equals the flat buffer. train
/// and test carry F fitted values per observation: on multinomial each draw's
/// F columns are the category probabilities, rows summing to 1, the softmax
/// of the K forests plus any category offset set from R (a test offset set
/// from R applies to test, never to predict). varcount carries one set of
/// split counts per forest that keeps them, slab j forest j's: K on
/// multinomial, the mean-forest count on an amplitude-coupled model (BCF's
/// prognostic forest is slab 0). sigma is the pinned 1 on probit, logistic,
/// ordinal, nbinom and multinomial, and NaN on a sampler with a variance
/// forest, which has no single residual scale; k, varprobs, shape and
/// residualDf are untouched on multinomial, since no multinomial sampler
/// carries them.
/// Value-initialize with DBARTS_RESULTS_INIT (sets structSize, zeroes the rest):
///   dbarts_results results = DBARTS_RESULTS_INIT;
typedef struct dbarts_results_t {
  size_t structSize;  ///< caller sets to sizeof(dbarts_results)
  double* sigma;      ///< numSamples x numChains
  double* train;      ///< numObservations x F x numSamples x numChains
  double* test;       ///< numTestObservations x F x numSamples x numChains
  uint32_t* varcount; ///< numPredictors x V x numSamples x numChains
  /// numSamples x numChains; relative to the data's scale however the leaf
  /// prior is written, so under a named sd it is that scale over the spread
  double* k;
  double* varprobs;   ///< numPredictors x numSamples x numChains
  double* logLikelihood; ///< numObservations x numSamples x numChains
  double* shape;    ///< numSamples x numChains, the nbinom r per draw
  double* residualDf;    ///< numSamples x numChains, the Student-t nu per draw
  /* 1.0-0 field boundary: every future append goes below this line, never
     above. An append after 1.0-0 bumps DBARTS_C_API_MINOR; a pre-1.0-0 one
     extends the initial field set above it and moves no version constant. */
} dbarts_results;

/// True when the caller's struct (per structSize) actually carries `field`.
/// The sizeof operand is unevaluated, so this never dereferences past the
/// caller's buffer. Every size-first struct here reads its optional members
/// through it, whether the library writes them (dbarts_results) or reads them
/// (dbarts_predictor_source).
#define DBARTS_HAS_FIELD(type, ptr, field) \
  ((ptr)->structSize >= offsetof(type, field) + sizeof((ptr)->field))

/// The dbarts_results spelling of DBARTS_HAS_FIELD.
#define DBARTS_RESULTS_HAS(r, field) DBARTS_HAS_FIELD(dbarts_results, r, field)

/// Value-initializer: sets structSize (the leading member, offset 0) and zeroes
/// the field pointers. Prefer it to hand-setting structSize - dbarts_sampler_run
/// rejects a zero structSize rather than silently producing no output. Every
/// member is spelled out so a consumer building under -Wextra sees no
/// missing-field-initializer warning pointing into this header; an appended
/// field extends this list too.
///   dbarts_results results = DBARTS_RESULTS_INIT;
#define DBARTS_RESULTS_INIT \
  { sizeof(dbarts_results), NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, \
    NULL }

/// One SAVED draw of one chain, handed to a dbarts_draw_callback while the
/// engine holds it. The LIBRARY fills structSize with its own sizeof here (the
/// other direction from dbarts_results, which the caller fills), so a consumer
/// compiled against a NEWER header reads a field the installed library may not
/// have through DBARTS_DRAW_HAS, and one compiled against an older header
/// simply reads the prefix it knows. Fields append monotonically below the
/// marked boundary and never reorder.
///
/// PRESENCE AND ABSENCE. A channel the fit carries is non-NULL when the caller
/// stores it or names it at registration (dbarts_draw_channel): one named and
/// not stored, results NULL included, is computed into per-chain scratch for
/// the callback, and one neither named nor stored is NULL and not computed at
/// all, the log-likelihood pass included. A channel pointer is NULL wherever
/// the fit does not carry that channel (the variance pair off a heteroscedastic
/// model, the forest pair and glue off a multi-forest coupling,
/// ordinalThresholds off ordinal, splitProbabilities off DART, latents off a
/// family that augments nothing) and wherever the model cannot define it for
/// this draw - the test blend of a coupling with no test treatment vector, the
/// log-likelihood of one whose blended location the response cannot score. A
/// scalar that does not apply is NaN, since a double has no absent value: sigma
/// on a sampler with a variance forest, whose varianceFits is the residual
/// scale row by row. So a callback tests the channel, never the family.
///
/// LAYOUT, observation fastest throughout: train is numObservations x
/// numFittedValuesPerObservation (F, as
/// dbarts_sampler_numFittedValuesPerObservation reports: K on multinomial, 1
/// on every other model), test the same over numTestObservations,
/// varianceFits and logLikelihood numObservations, varianceTestFits
/// numTestObservations, forestFits numObservations x numForests forest-major,
/// glue the ragged per-forest amplitude vector numAmplitudes long and
/// forest-major, splitProbabilities numPredictors, ordinalThresholds
/// numOrdinalThresholds, latents numObservations, and varcount numPredictors x
/// numVariableCountForests
/// forest-major within the draw (V slabs, as
/// dbarts_sampler_numVariableCountForests reports, on either route). Both
/// indices are 0-based, and drawIndex
/// counts the saved draws of THIS run call rather than the sampler's life.
///
/// VALIDITY IS THE CALL AND NO LONGER. A stored channel's pointer is into the
/// caller's own result buffer and outlives the call, but a channel the caller
/// opted out of storing is per-chain SCRATCH that the chain's next draw
/// overwrites, and nothing in this struct tells the two apart. Copy or reduce
/// inside the call.
typedef struct dbarts_draw_t {
  size_t structSize;    ///< the library sets it; read fields through DBARTS_DRAW_HAS
  size_t chainIndex;
  size_t drawIndex;     ///< 0-based over the saved draws of THIS run call
  size_t numObservations;
  size_t numTestObservations;
  size_t numPredictors;
  size_t numFittedValuesPerObservation; ///< F: 1, or K on multinomial
  size_t numVariableCountForests; ///< varcount slabs in this draw
  size_t numForests;
  size_t numAmplitudes;           ///< glue entries in this draw
  size_t numOrdinalThresholds;
  const double* train;
  const double* test;
  const double* varianceFits;
  const double* varianceTestFits;
  const double* forestFits;
  const double* glue;
  const double* splitProbabilities;
  const double* logLikelihood;
  const double* ordinalThresholds;
  const uint32_t* varcount;
  /// the augmentation values this draw's trees were drawn from, as
  /// dbarts_sampler_getLatents reports them; NULL where the family augments
  /// none
  const double* latents;
  double sigma;   ///< NaN on a sampler with a variance forest
  double k;
  double shape;   ///< NaN off a count (nbinom) response
  double residualDf;   ///< NaN off a Student-t residual distribution
  /* 1.0-0 field boundary: every future append goes below this line, never
     above, and bumps DBARTS_C_API_MINOR after 1.0-0. */
} dbarts_draw;

/// The dbarts_draw spelling of DBARTS_HAS_FIELD: true when the LIBRARY that
/// filled this draw carries `field`. A consumer reads it only for a field
/// appended after the header it was built against.
#define DBARTS_DRAW_HAS(d, field) DBARTS_HAS_FIELD(dbarts_draw, d, field)

/// A per-draw observer, registered with dbarts_sampler_setDrawCallback and
/// called once per SAVED draw per chain, immediately after the engine settles
/// that draw, with the context registered beside it. A sweep discarded as
/// burn-in never reaches it. It observes: nothing in the draw may be written
/// through, and no sampler state may be mutated from inside it. Every
/// dbarts_sampler_* entry on this sampler, the setters and the run included, is
/// refused there, as from a sweep hook (DURING A RUN, above).
///
/// RETURN. 0 continues. A positive value is a deliberate stop and a negative
/// value the callback's failure; the run treats the two alike, and either
/// NONZERO value ABORTS it: every chain stops at its next sweep boundary, the
/// caller discards the results, and the run drops the saved trees it wrote,
/// exactly as on the interrupt path: the store serves the earlier runs' draws
/// the stopped one did not overwrite, oldest first, and
/// dbarts_sampler_numSavedSamples counts them. dbarts_sampler_run reports no
/// status, so a callback that wants to say WHY records it in its own context
/// and the caller reads that after the run; a callback that merely disagrees
/// with a draw records and returns 0.
///
/// CONCURRENCY. Calls for different chains may run CONCURRENTLY, on whichever
/// worker thread owns each chain, and the engine takes NO lock around the
/// call: one would make every chain wait on the slowest callback, which is the
/// cost this mechanism exists to avoid. A callback touching shared state owns
/// its own synchronization; the discipline that needs none is a write
/// addressed by (chainIndex, drawIndex), disjoint by construction. Calls
/// within one chain are ordered by drawIndex.
///
/// NO R ALLOCATION INSIDE THE CALLBACK, EVER - not Rf_allocVector, not
/// PROTECT, and in C++ not the CONSTRUCTION OR DESTRUCTION of an Rcpp proxy
/// type (Rcpp::NumericVector and its siblings touch the protection stack on
/// both, allocation visible or not; take the raw double* out before the run).
/// R's evaluator, allocator and protection stack are single-threaded, and any
/// R allocation may collect objects nothing protected on the worker's behalf.
/// An interrupt cannot land while a call is running either, so a callback that
/// blocks hangs the session with no Ctrl-C.
///
/// RAISING. The callback MAY raise an R error (Rf_error) on an INLINE run -
/// one where the callback reaches this thread rather than a worker, which is
/// any run with min(numThreads, numChains) <= 1 (set the thread count with
/// dbarts_sampler_setNumThreads and read the chain count with
/// dbarts_sampler_numChains). That raise is the one R call the ban above
/// admits, its own allocation included, and it must be R's error jump: a
/// longjmp to a setjmp of the caller's own abandons the context R establishes
/// around this call and leaves R reading a dead one.
///
/// NO C++ EXCEPTION MAY ESCAPE THE CALLBACK, on any thread: a C++ consumer
/// catches its own (Rcpp::stop's included) in its wrapper, keeps it in its
/// context, returns a negative value and re-raises after dbarts_sampler_run
/// returns. dbarts still catches one at the call as a safety net and hands it
/// back to R as an error carrying its what(), the run ending as a raise ends
/// it, but that net is no portable contract between libraries: across
/// separately built C++ runtimes (Windows DLLs, say) an exception need not
/// unwind through dbarts' frames at all.
///
/// The call into the callback is made under
/// R_UnwindProtect, so the jump becomes a C++ unwind AT THE CALLBACK:
/// the run stops there and every frame between the callback and this entry,
/// the library's own included, is destroyed before the error is handed back to
/// R, so the entry does NOT return. The sampler is left exactly as a nonzero
/// return leaves it - the caller discards these results, and the saved trees
/// the run wrote are dropped; the handle itself stays valid, and a later run
/// or a destroy is safe.
///
/// What no jump can undo is the CALLER's own frames above dbarts_sampler_run:
/// they are skipped just as they would be under any other R error, so a caller
/// holding C++ objects across the run wraps its own call in R_UnwindProtect,
/// exactly as this entry wraps the callback.
///
/// From a WORKER thread a raise is still undefined - the jump would leave a
/// context the main thread established, on a stack that is not the main
/// thread's - so a callback that cannot know which run it is in records the
/// disagreement and returns nonzero instead.
///
/// The typedef is generated from a one-entry list, as the sweep hook's is,
/// whose text the compile-time token folds, so a changed parameter moves it.
#define DBARTS_DRAW_CALLBACK_TYPE(X) \
  X(int, dbarts_draw_callback, (void* context, const dbarts_draw* draw))
#define DBARTS_FUNCTION_TYPEDEF(ret, name, params) typedef ret (*name) params;
DBARTS_DRAW_CALLBACK_TYPE(DBARTS_FUNCTION_TYPEDEF)

/// Where a compiled fit callback (dbarts_fit_callback, declared for C++ after
/// this file's C declarations) writes one draw's values, valid only during the
/// call. The library sets structSize to its own sizeof, so a callback built
/// against a newer header compares it with a field's end before reading a
/// field appended later. values holds length doubles, the count given in R as
/// n.callback.values, at the draw's place in the values the fit keeps; a value
/// the callback does not write is kept as NA. context is the address held by
/// the external pointer given to dbarts_makeFitCallbackPointer as its context,
/// or NULL, as it is for a pointer from RcppXPtrUtils::cppXPtr().
typedef struct dbarts_draw_result_t {
  size_t structSize; ///< the library sets it to sizeof(dbarts_draw_result)
  size_t length;     ///< the values the callback writes
  double* values;    ///< length values, this draw's place in the fit
  void* context;     ///< the pointer's context, NULL without one
  /* 1.0-0 field boundary: every future append goes below this line, never
     above, and bumps DBARTS_C_API_MINOR after 1.0-0. The struct ends on a
     pointer, so it has no tail padding an appended field could fall into. */
} dbarts_draw_result;

/// The compiled fit callback's type as a one-entry list, whose text the
/// compile-time token folds in C and C++ alike; its typedef,
/// dbarts_fit_callback, is emitted for C++ alone, after this file's C
/// declarations.
#define DBARTS_FIT_CALLBACK_TYPE(X) \
  X(int, dbarts_fit_callback, \
    (const dbarts_draw& draw, dbarts_draw_result& result))

/// A predictor column's type. Ordinal columns are cut on their values;
/// categorical ones carry 0-based category codes and split by subset mask;
/// ordered-factor ones carry 0-based level codes whose order is meaningful,
/// so they are cut on those codes rather than masked.
///
/// All six ABI enums are generated from a list macro, which is also what
/// the compile-time token folds: an enumerator ADDED to the enum body
/// directly would be invisible to a hand-kept fold, while one added to the
/// list cannot be. DBARTS_ENUMERATOR is the shared body emitter, #undef'd
/// after the last list below.
#define DBARTS_COLUMN_TYPE_LIST(X) \
  X(DBARTS_COLUMN_ORDINAL, 0) \
  X(DBARTS_COLUMN_CATEGORICAL, 1) \
  X(DBARTS_COLUMN_ORDERED_FACTOR, 2)
#define DBARTS_ENUMERATOR(name, value) name = value,
typedef enum { DBARTS_COLUMN_TYPE_LIST(DBARTS_ENUMERATOR) } dbarts_column_type;

/// A borrowed, self-describing view of predictor values: what
/// dbarts_sampler_predict takes instead of a bare pointer. The caller MUST set
/// structSize to sizeof(dbarts_predictor_source) as it compiled it; the library
/// reads only fields whose end offset falls within structSize, so a caller
/// built against an older (smaller) header is never read past, and a zero
/// structSize is an error rather than a source of silent nulls. Fields append
/// monotonically below the marked boundary and never reorder. Nothing here is
/// retained: the values are replayed during the call and nothing outlives it.
///
/// numRows x numColumns is the shape the argument declares of ITSELF, which is
/// what a caller's own width must agree with - the entry refuses a numColumns
/// that disagrees with the sampler rather than reading whatever lies past the
/// caller's matrix.
///
/// Storage is dense, compressed-column (CSC), or a mix. Without a map
/// (columnSources null) a dense-backed column sits at its own index in
/// whichever channel its kind selects. With one, column j reads dense column
/// columnSources[j] when that is >= 0 and CSC column ~columnSources[j] when
/// it is < 0; the CSC triple is the usual (column pointers of length
/// numCscColumns + 1, row indices, values), and a CSC column's absent rows
/// read its declared reference code when the sampler holds that column
/// categorical, 0 otherwise. The triple's STRUCTURE is trusted, not checked:
/// the R side validates a CSC matrix before it reaches the engine, but this
/// entry replays pointers as handed, so non-decreasing column pointers whose
/// last entry is the stored-entry count, and row indices in [0, numRows), are
/// the caller's to guarantee; a violation reads out of bounds rather than
/// raising.
///
/// columnTypes and categoryCounts describe the view's own typing, and the
/// entry that takes this struct is a replay path, where the SAMPLER's store
/// already fixes both for each column it names. They are
/// therefore checked for well-formedness and otherwise IGNORED: no column's
/// type or category count is ever taken from the argument, and declaring them
/// against a sampler that holds otherwise changes nothing. referenceCodes, by
/// contrast, IS read - it is what a CSC column's absent rows decode to.
///
/// Both stay ABOVE the boundary rather than being dropped. They are the only
/// fields a source needs to describe a typing the SAMPLER does not already fix,
/// which is the one thing a predictor view cannot say about itself once they
/// are gone, and this is the last release in which they can be placed rather
/// than appended. They cost a filling caller nothing - null is "nothing
/// declared" - and what a caller does fill is checked, so a malformed
/// declaration is refused here rather than the first time an entry reads one.
///
/// Value-initialize with DBARTS_PREDICTOR_SOURCE_INIT (sets structSize, zeroes
/// the rest), or build the dense case with dbarts_dense_predictor_source():
///   dbarts_predictor_source x = DBARTS_PREDICTOR_SOURCE_INIT;
typedef struct dbarts_predictor_source_t {
  size_t structSize;              ///< caller sets to sizeof(dbarts_predictor_source)
  size_t numRows;
  size_t numColumns;
  const double* denseValues;      ///< column-major, numRows x numColumns
  size_t numCscColumns;           ///< CSC columns; 0 when there is no CSC part
  const int32_t* cscColumnPointers; ///< length numCscColumns + 1
  const int32_t* cscRowIndices;
  const double* cscValues;
  const int32_t* columnSources;   ///< NULL = identity; >= 0 dense col; < 0 CSC col ~v
  const int32_t* columnTypes;     ///< dbarts_column_type per column; declared
                                  ///< and checked; no entry reads it
  const uint32_t* categoryCounts; ///< declared and checked; no entry reads it
  const int32_t* referenceCodes;  ///< per column; < 0 = declared none
  /* 1.0-0 field boundary: appends go below, never above. */
  /// The code channel: a second column-major block, numDenseCodeColumns
  /// columns by numRows rows, holding the int32 level codes of the dense
  /// columns the SAMPLER holds as factors, with INT_MIN (R's NA_INTEGER)
  /// marking a missing code. It saves a caller whose factor columns are
  /// already integers the widening loop and the double block that loop needs.
  /// The replay saves the block as well: it reads the codes where they lie
  /// rather than widening one, dbarts_sampler_predict routing each row by
  /// comparing its code against an integer threshold.
  /// A missing code is admitted only where the sampler's own training column
  /// had missing values; a test source carrying one on a column complete in
  /// training is refused, exactly as a NaN in the double channel is.
  ///
  /// ONE rule decides which channel a column reads, and it is the SAME index
  /// in either. A dense-backed column j (columnSources[j] >= 0, the identity
  /// when columnSources is NULL) that the sampler holds as a factor reads
  /// code column columnSources[j] of this block, which must be less than
  /// numDenseCodeColumns; every other dense-backed column reads double column
  /// columnSources[j] of denseValues, which must be less than numColumns. An
  /// entry refuses a source that breaks either bound, or that leaves NULL a
  /// channel one of its columns needs.
  ///
  /// So under the identity map the code block is indexed by predictor
  /// position and must be wide enough for the last factor column's position,
  /// its other columns unread. A caller that wants both blocks packed over
  /// the columns they serve supplies an explicit columnSources naming each
  /// column's index WITHIN the channel its kind selects. A caller that does
  /// not know which columns the sampler holds as factors leaves denseCodes
  /// NULL, which is exactly what every caller written before this field does.
  const int32_t* denseCodes;
  size_t numDenseCodeColumns;     ///< columns in denseCodes; 0 when there is
                                  ///< no code channel
} dbarts_predictor_source;

/// Value-initializer: sets structSize (the leading member, offset 0) and zeroes
/// everything else, which reads as "dense block, no map, nothing declared".
#define DBARTS_PREDICTOR_SOURCE_INIT \
  { sizeof(dbarts_predictor_source), 0, 0, NULL, 0, NULL, NULL, NULL, NULL, \
    NULL, NULL, NULL, NULL, 0 }

/// The dense spelling: a plain column-major numRows x numColumns block, which
/// is the shape the predictor argument took before this struct existed.
static inline dbarts_predictor_source
dbarts_dense_predictor_source(const double* values, size_t numRows,
                              size_t numColumns) {
  dbarts_predictor_source source = DBARTS_PREDICTOR_SOURCE_INIT;
  source.numRows = numRows;
  source.numColumns = numColumns;
  source.denseValues = values;
  return source;
}

/// The leaf model a sampler's forests carry. No entry here reports one: the
/// enumeration is the ABI's name for what an R-side calibration read answers,
/// kept so the two surfaces number the leaf models alike.
#define DBARTS_LEAF_MODEL_LIST(X) \
  X(DBARTS_LEAF_CONSTANT, 0) \
  X(DBARTS_LEAF_MONOTONE, 1) \
  X(DBARTS_LEAF_LINEAR, 2) \
  X(DBARTS_LEAF_GP, 3)
typedef enum { DBARTS_LEAF_MODEL_LIST(DBARTS_ENUMERATOR) } dbarts_leaf_model;

/// The response family a sampler is built with, or (the R side's default)
/// dispatch on the response shape. 1-6 mirror the engine's own family order;
/// 7 and 8 name two cases that order alone cannot carry: STUDENT is a
/// Student-t residual distribution riding a gaussian family
/// (dbarts_sampler_family never reports it - a Student-t sampler's family IS
/// gaussian), and MULTINOMIAL is the K-forest softmax. AUTO likewise never
/// comes back: it is what an R-side specification may ask for, and creation
/// resolves it. So dbarts_sampler_family is the only entry here that speaks
/// this enumeration, and it reports 1-6 or 8.
#define DBARTS_FAMILY_LIST(X) \
  X(DBARTS_FAMILY_AUTO, 0) \
  X(DBARTS_FAMILY_GAUSSIAN, 1) \
  X(DBARTS_FAMILY_PROBIT, 2) \
  X(DBARTS_FAMILY_LOGISTIC, 3) \
  X(DBARTS_FAMILY_AFT, 4) \
  X(DBARTS_FAMILY_ORDINAL, 5) \
  X(DBARTS_FAMILY_NBINOM, 6) \
  X(DBARTS_FAMILY_STUDENT, 7) \
  X(DBARTS_FAMILY_MULTINOMIAL, 8)
typedef enum { DBARTS_FAMILY_LIST(DBARTS_ENUMERATOR) } dbarts_family;

/// How a sampler reads its weights. PRECISION: a weight multiplies the row's
/// precision, the row's variance the residual one over it. FREQUENCY: a weight
/// counts identical observations, the row standing for that many, and 0 leaves
/// it out of the likelihood.
#define DBARTS_WEIGHTS_TYPE_LIST(X) \
  X(DBARTS_WEIGHTS_PRECISION, 1) \
  X(DBARTS_WEIGHTS_FREQUENCY, 2)
typedef enum { DBARTS_WEIGHTS_TYPE_LIST(DBARTS_ENUMERATOR) } dbarts_weights_type;

/// A complete description of a sampler of one forest, every value resolved:
/// the data, the response family, the priors, the run settings and the seeds.
/// The caller MUST set structSize to sizeof(dbarts_sampler_spec) as it
/// compiled it, which DBARTS_SAMPLER_SPEC_INIT does.
///
/// Nothing here says "the default": the initializer holds dbarts()'s defaults
/// for a gaussian response wherever they are numbers, and a caller writes over
/// what differs. It must give x, y, numThreads if more than one, the seeds and,
/// for a family with a residual scale (GAUSSIAN, STUDENT, AFT), sigmaEstimate,
/// whose default dbarts() takes from a regression of the response. The values
/// dbarts() resolves per family, beside the initializer's:
///   nodeScale  0.5 under GAUSSIAN, STUDENT and AFT; 3 under PROBIT, ORDINAL
///              and NBINOM; pi * sqrt(3) under LOGISTIC
///   kIsDrawn   1 under PROBIT, LOGISTIC and NBINOM, with kPriorDf 1.5 and
///              kPriorScale 2, k then the starting value; 0 elsewhere
///   weightsType  FREQUENCY under LOGISTIC, NBINOM, PROBIT and ORDINAL
///
/// The struct grows by appending fields, under these rules.
/// - Zero means absent: an appended field whose bytes are all zero (0, NULL)
///   leaves the sampler the one a library without the field builds, and the
///   initializer zeroes what it does not set.
/// - The library reads structSize bytes and takes every field past them as
///   zero, so a description compiled against an older header means what it
///   meant.
/// - A description larger than the library's own is accepted only where every
///   byte past the library's is zero, and is refused (DBARTS_UNSUPPORTED,
///   naming the first such byte) otherwise: a newer caller that asks for
///   nothing new runs on an older library, and one that asks for something new
///   is told.
/// - numTrees, base and power describe the one forest. A later description of
///   several forests states each forest's own, and these are then not read;
///   the leaf prior's fields keep one meaning, the model's.
/// - family names the likelihood. AUTO is refused (DBARTS_INVALID_ARGUMENT);
///   GAUSSIAN to STUDENT are created; MULTINOMIAL and every larger value are
///   reserved and refused (DBARTS_UNSUPPORTED). No value is ever renumbered.
/// - A field is read only under the families named beside it, a set that may
///   grow and never shrinks. trials is refused outside its families rather than
///   left unread.
/// - An array of structs that a later description adds is read at the element
///   size the caller states, once, for the array.
///
/// Every pointer is borrowed for the creation alone, with one exception: a
/// compressed sparse column of x stays the caller's arrays, which must outlive
/// the sampler. The two sources are pointers so that the struct they name may
/// grow by its own rule.
typedef struct dbarts_sampler_spec_t {
  size_t structSize; ///< caller sets to sizeof(dbarts_sampler_spec)

  /* the data; n and p are x's rows and columns */
  /// The predictors, whose columnTypes and categoryCounts are READ here, as
  /// nothing else fixes them: a NULL columnTypes is all ordinal, and a count of
  /// 0 the largest code plus one.
  const dbarts_predictor_source* x;
  /// n responses: numbers under GAUSSIAN and STUDENT, 0 or 1 under PROBIT and
  /// LOGISTIC, the successes under LOGISTIC with trials, log times under AFT,
  /// levels counted from 1 under ORDINAL, counts under NBINOM.
  const double* y;
  const double* trials;         ///< LOGISTIC: n trial counts, NULL for a 0/1 y
  const double* weights;        ///< n of them, or NULL
  int weightsType;              ///< a dbarts_weights_type, read with weights
  const double* offset;         ///< n of them, or NULL
  const double* survivalStatus; ///< AFT: n of them, 1 an event, 0 censored
  const dbarts_predictor_source* xTest; ///< NULL or 0 rows for no test set
  const double* testOffset;     ///< one per test row, or NULL
  uint32_t numCuts;             ///< the most cuts of every numeric column, 1
                                ///< to 65533
  const uint32_t* maxNumCuts;   ///< p of them in numCuts' place, or NULL
  int useQuantiles;             ///< cut at quantiles rather than evenly

  /* the family */
  int family;             ///< a dbarts_family, GAUSSIAN to STUDENT
  double sigmaEstimate;   ///< GAUSSIAN, STUDENT, AFT: the residual sd at the start
  int sigmaIsFixed;       ///< those: hold it there, and read no prior
  double sigmaPriorDf;    ///< those: the chi-squared prior's df
  double sigmaPriorScale; ///< those: qchisq(1 - q, df) / df, q the prior
                          ///< probability that the sd is below sigmaEstimate
  double residualDf;      ///< STUDENT: positive fixes it, 0 estimates it
  size_t numCategories;   ///< ORDINAL: the levels, at least 2
  double shape;           ///< NBINOM: positive fixes it, else estimated

  /* the leaf prior */
  double k;           ///< the prior's sd of the whole fit is nodeScale over k
  double nodeScale;   ///< under GAUSSIAN, STUDENT and AFT on the response,
                      ///< less its offset, scaled to run from -0.5 to 0.5;
                      ///< elsewhere on the latent one
  double namedSd;     ///< the prior's sd in the response's units in place of
                      ///< nodeScale over k, 0 for none
  int kIsDrawn;       ///< draw k under a chi prior, starting at k
  double kPriorDf;    ///< read with kIsDrawn
  double kPriorScale; ///< read with kIsDrawn; may be infinite

  /* the tree prior */
  size_t numTrees;
  double base, power; ///< a node at depth d splits with probability
                      ///< base / (1 + d)^power
  /// The probability of a split on each column: p of them, none negative, that
  /// sum to 1 (to 1.5e-8), refused otherwise; NULL for equal ones.
  const double* splitProbabilities;
  /// Draw them instead, under a symmetric Dirichlet prior whose p parameters
  /// sum to alpha, where alpha / (alpha + dartRho) has a Beta(dartA, dartB)
  /// prior. The fields below are read with it.
  int useDart;
  double dartA, dartB;    ///< a smaller dartA favors fewer columns
  double dartRho;         ///< 0 for p
  double dartAlpha;       ///< alpha, or where dartUpdateAlpha its first value
  int dartUpdateAlpha;    ///< draw alpha
  size_t dartUpdateDelay; ///< iterations before the first draw of them

  /* the run */
  size_t numChains;
  size_t numThreads;
  size_t numThin;           ///< keep every numThin-th iteration
  int keepTrees;
  size_t numSamplesToStore; ///< draws of trees kept a chain, with keepTrees
  int verbose;
  size_t printEvery;        ///< with verbose, kept iterations between lines; at
                            ///< least 1 even without it
  int singlePrecisionResidual; ///< GAUSSIAN only
  /// Either hasSeed with seed, every value of which is valid and from which
  /// each chain's own is drawn, or chainSeeds, numChains of them used as they
  /// stand; chainSeeds is read first. A description with neither is refused.
  int hasSeed;
  uint32_t seed;
  const uint32_t* chainSeeds;

  /* the engine's limits: the first changes what is proposed, the middle two
     the time alone, and the last the time, the memory and the rounding */
  /// A forest grown from its roots tries every way of splitting a categorical
  /// column's levels in two where at most this many, 2 to 30, reach the node,
  /// and past it only the cuts of those levels sorted by their means.
  size_t categoricalExhaustiveCap;
  /// Test rows at which a chain shares their fitting among its threads, 0 for
  /// any number.
  size_t testFitParallelCutoff;
  /// Rows times trees times draws at which a prediction is shared among the
  /// threads, 0 for the initializer's.
  size_t predictParallelCutoff;
  /// The fraction of rows a compressed sparse column of x stores a value for,
  /// 0 to 1, at or below which the column is kept sparse.
  double sparseDensityThreshold;
  /* 1.0-0 field boundary: every future append goes below this line, never
     above, and bumps DBARTS_C_API_MINOR after 1.0-0. The struct ends on a
     double, so it has no tail padding an appended field could fall into. */
} dbarts_sampler_spec;

/// Value-initializer: sets structSize, dbarts()'s defaults for a gaussian
/// response where they are numbers, NULL for every vector and no seed. Every
/// member is spelled out in order; a later field is 0 here unless its own
/// default says otherwise.
///   dbarts_sampler_spec spec = DBARTS_SAMPLER_SPEC_INIT;
#define DBARTS_SAMPLER_SPEC_INIT \
  { sizeof(dbarts_sampler_spec), \
    /* x to testOffset */ NULL, NULL, NULL, NULL, DBARTS_WEIGHTS_PRECISION, \
    NULL, NULL, NULL, NULL, \
    /* numCuts, maxNumCuts, useQuantiles */ 100, NULL, 0, \
    /* family; sigma's estimate, fixed, df, scale */ DBARTS_FAMILY_GAUSSIAN, \
    0.0, 0, 3.0, 0.19479145805172779, \
    /* residualDf, numCategories, shape */ 0.0, 0, 0.0, \
    /* k, nodeScale, namedSd, kIsDrawn, kPriorDf, kPriorScale */ 2.0, 0.5, \
    0.0, 0, 1.5, 2.0, \
    /* numTrees, base, power, splitProbabilities */ 75, 0.95, 2.0, NULL, \
    /* useDart, a, b, rho, alpha, updateAlpha, updateDelay */ 0, 0.5, 1.0, \
    0.0, 1.0, 1, 100, \
    /* numChains, numThreads, numThin */ 4, 1, 1, \
    /* keepTrees, numSamplesToStore, verbose, printEvery */ 0, 0, 0, 100, \
    /* singlePrecisionResidual, hasSeed, seed, chainSeeds */ 0, 0, 0, NULL, \
    /* the engine's limits */ 10, 65536, 50000, 0.2 }

/// What dbarts_sampler_setResponse and dbarts_sampler_setOffset return, as an
/// int. NONE is the capability 0: the sampler admits no such swap and nothing
/// was touched. DONE and SCALE_KEPT both say the swap was made, so a caller
/// asking whether it happened tests for a positive value, not for 1: a call
/// made during the sampler's own run answers DBARTS_INVALID_ARGUMENT, which is
/// negative, and swaps nothing. SCALE_KEPT says in addition that the call asked
/// for updateScale and the response transform in force was kept all the same;
/// each entry states when.
#define DBARTS_SWAP_STATUS_LIST(X) \
  X(DBARTS_SWAP_NONE, 0) \
  X(DBARTS_SWAP_DONE, 1) \
  X(DBARTS_SWAP_SCALE_KEPT, 2)
typedef enum { DBARTS_SWAP_STATUS_LIST(DBARTS_ENUMERATOR) } dbarts_swap_status;

/// What a chain view's operations return, as an int (dbarts_chain_view), and,
/// for INVALID_ARGUMENT, what an entry with a capability status returns during
/// the sampler's own run. Zero is success, a positive value a success with a
/// note and a negative value a failure that touched nothing; codes may be
/// added, so a caller tests the sign and treats an unknown negative value as a
/// failure. UNSUPPORTED: the chain cannot do this at all. INVALID_ARGUMENT: the
/// call is wrong. A view returns a status rather than raising, since it runs on
/// whatever thread runs the hook. Each status carries its words beside its
/// value, so none is added without them; the compile-time token folds both.
#define DBARTS_STATUS_LIST(X) \
  X(DBARTS_OK, 0, "success") \
  X(DBARTS_UNSUPPORTED, -1, "not supported by this sampler") \
  X(DBARTS_INVALID_ARGUMENT, -2, "invalid argument")
#define DBARTS_STATUS_ENUMERATOR(name, value, words) name = value,
typedef enum { DBARTS_STATUS_LIST(DBARTS_STATUS_ENUMERATOR) } dbarts_status;
#undef DBARTS_STATUS_ENUMERATOR

/// The channels a draw callback reads, one flag per pointer channel of
/// dbarts_draw, combined with | as dbarts_sampler_setDrawCallback's channels.
/// VARIANCE names the pair varianceFits and varianceTestFits. The scalars
/// (sigma, k, shape, residualDf) cost nothing and are always filled.
/// DBARTS_DRAW_ALL names exactly the channels of this list: a binary built
/// against this header never pays for a channel a later dbarts adds, which it
/// could not read, and one rebuilt against a later header names that header's.
#define DBARTS_DRAW_CHANNEL_LIST(X) \
  X(DBARTS_DRAW_TRAIN, 0x001) \
  X(DBARTS_DRAW_TEST, 0x002) \
  X(DBARTS_DRAW_VARIANCE, 0x004) \
  X(DBARTS_DRAW_FOREST_FITS, 0x008) \
  X(DBARTS_DRAW_GLUE, 0x010) \
  X(DBARTS_DRAW_SPLIT_PROBABILITIES, 0x020) \
  X(DBARTS_DRAW_LOG_LIKELIHOOD, 0x040) \
  X(DBARTS_DRAW_ORDINAL_THRESHOLDS, 0x080) \
  X(DBARTS_DRAW_VARCOUNT, 0x100) \
  X(DBARTS_DRAW_LATENTS, 0x200)
typedef enum {
  DBARTS_DRAW_CHANNEL_LIST(DBARTS_ENUMERATOR)
} dbarts_draw_channel;
// stays defined: DBARTS_DRAW_ALL expands through it where it is used
#define DBARTS_DRAW_OR_FLAG(name, value) | value
#define DBARTS_DRAW_ALL (0u DBARTS_DRAW_CHANNEL_LIST(DBARTS_DRAW_OR_FLAG))
#undef DBARTS_ENUMERATOR

/// One chain as a sweep hook sees it. The library fills the view before each
/// call of the hook, and it is valid for that call alone. Its operations reach
/// this chain and no other, are called as view->setOffset(view, offset), and
/// are function pointers rather than entries of DBARTS_C_API_LIST, so a worker
/// never resolves one through the stubs, whose first call reaches R. They
/// allocate nothing, call no R API and return a dbarts_status.
///
/// setOffset copies numObservations values into the chain's own offset, with
/// the response transform held, never re-derived, and the chain draws against
/// it from this sweep on, until the hook writes it again or a sampler-wide
/// offset - dbarts_sampler_setOffset, or the R object's setOffset or setData -
/// puts every chain back on that one. DBARTS_OK on a write;
/// DBARTS_INVALID_ARGUMENT where a value is not finite.
///
/// setSigma holds this chain's residual standard deviation at sigma (original
/// response scale) until its next call or the chain's next draw of it, as
/// dbarts_sampler_setSigma does for every chain. DBARTS_OK on a write;
/// DBARTS_UNSUPPORTED where the model fixes sigma, as dbarts_sampler_setSigma
/// answers 0; DBARTS_INVALID_ARGUMENT on a sigma that is not finite and
/// positive.
///
/// drawSharedLevelShift draws, from this chain's generator, the level the
/// forest shares with a Gaussian level the caller holds, and moves the forest
/// by it. precision and location are the caller's Gaussian factor on the
/// amount S its own level falls by, on the original response scale (the
/// probit latent's, or the log-odds for a logistic response): its exact
/// conditional along exactly the levels it will lower by S, computed from its
/// state at the call. For K group intercepts, each the first coordinate of an
/// effect b_j with prior N(0, Sigma), that is precision = K (Sigma^-1)_11 and
/// location = sum_j (Sigma^-1 b_j)_1 / precision, not K / Sigma_11 when an
/// intercept is correlated with the effect's other coordinates. Precision 0 is
/// a flat factor on such a level. A caller with no level to lower must not
/// call: the forest would rise by S with nothing to compensate it. On
/// DBARTS_OK the chain has added S to the forest's fit on every training row
/// and lowered its offset by S, so that fit plus offset is unchanged on every
/// row, and has written S to *shift; the caller then lowers its own level by
/// exactly S before it next conditions on the forest. The lowered offset is
/// the chain's own, as after setOffset, until the hook writes it again or a
/// sampler-wide offset replaces it. S is 0, with nothing drawn, when no tree
/// can move this sweep. DBARTS_UNSUPPORTED, nothing drawn or touched, unless
/// the sampler has one mean forest of constant or monotone constant leaves,
/// no combiner, no variance forest, double residual storage, and a gaussian
/// response with normal errors, a probit response or a logistic response,
/// binary or binomial: properties fixed at creation. DBARTS_INVALID_ARGUMENT,
/// nothing drawn or touched, on a precision negative or not finite, a location
/// not finite, or a factor that is not finite once converted to the forest's
/// internal scale. The checks run in that order: the arguments
/// (DBARTS_INVALID_ARGUMENT), then the sampler (DBARTS_UNSUPPORTED), then
/// whether a tree can move (S = 0), then the converted factor
/// (DBARTS_INVALID_ARGUMENT).
///
/// The library sets structSize to its own sizeof, as it does in dbarts_draw,
/// so a consumer reads a member appended after the header it was built against
/// through DBARTS_HAS_FIELD(dbarts_chain_view, view, member). internal is the
/// library's and never read or written by the caller. The operation members
/// are generated from DBARTS_CHAIN_VIEW_OPS, whose text the compile-time token
/// folds; a future operation appends to that list, which puts its member last,
/// and bumps DBARTS_C_API_MINOR after 1.0-0.
typedef struct dbarts_chain_view_t dbarts_chain_view;
#define DBARTS_CHAIN_VIEW_OPS(X) \
  X(int, setOffset, (dbarts_chain_view* view, const double* offset)) \
  X(int, setSigma, (dbarts_chain_view* view, double sigma)) \
  X(int, drawSharedLevelShift, (dbarts_chain_view* view, double precision, \
                                double location, double* shift))
#define DBARTS_CHAIN_VIEW_MEMBER(ret, name, params) ret (*name) params;
struct dbarts_chain_view_t {
  size_t structSize; ///< the library sets it
  size_t chainIndex;
  size_t numObservations;
  void* internal;    ///< the library's
  DBARTS_CHAIN_VIEW_OPS(DBARTS_CHAIN_VIEW_MEMBER)
  /* 1.0-0 field boundary: the members above are the initial set. An
     operation appended to DBARTS_CHAIN_VIEW_OPS lands after them, never
     before, and bumps DBARTS_C_API_MINOR after 1.0-0. */
};
#undef DBARTS_CHAIN_VIEW_MEMBER

/// A per-sweep hook, registered with dbarts_sampler_setSweepHook and called
/// before every sweep of every chain of a dbarts_sampler_run, burn-in
/// included, on the thread that owns the chain: a worker, or the calling
/// thread when the run is inline. chain is that chain's view. sweepIndex
/// counts this run's sweeps of the chain from 0, (numBurnIn + numSamples)
/// times the thinning rate of them, and isBurnIn is nonzero on the first
/// numBurnIn times the thinning rate. Calls for different chains may run
/// concurrently, as a draw callback's do; calls within one chain are ordered.
///
/// RETURN, by a draw callback's sign rule: 0 continues, a positive value is a
/// deliberate stop and a negative value the hook's failure. Either nonzero
/// value stops the run as a draw callback's does: every chain stops at its
/// next sweep boundary, the caller discards the results, the run's saved trees
/// are dropped and dbarts_sampler_run returns normally, so a hook that wants
/// to say why records it in its own context.
///
/// NO R CALL OF ANY KIND, on any path, an inline run's included: no allocation,
/// printing, error, random number or interrupt check, so one rule holds at
/// every thread count. An R error out of the hook leaves an inline run in
/// flight for good, every later entry called on the sampler refused. The hook
/// touches only its own chain, through the view; every dbarts_sampler_* entry
/// on this sampler is refused there (DURING A RUN, above). No C++ exception may
/// escape it: a consumer catches its own, keeps it, returns a negative value
/// and re-raises after the run, on a draw callback's rule, whose safety net
/// catches one here too.
#define DBARTS_SWEEP_HOOK_TYPE(X) \
  X(int, dbarts_sweep_hook, \
    (void* context, dbarts_chain_view* chain, size_t sweepIndex, \
     int isBurnIn))
DBARTS_SWEEP_HOOK_TYPE(DBARTS_FUNCTION_TYPEDEF)
#undef DBARTS_FUNCTION_TYPEDEF

// ---------------------------------------------------------------------------
// The single source of truth for the entry-point surface. Each
// entry is X(returnType, name, (parameterList), (argumentList)): the parameter
// list carries names so it also spells the forwarding stub's signature, and the
// argument list forwards those names. Registration (R_interface.cpp), the
// consumer stubs below, the provider-side binding asserts, and the compile-time
// token (C_interface.cpp) are all expansions of this one list, so a signature
// stated here is the only place it is stated. The readable Doxygen prototypes
// kept in the #else branch below are compile-time bound to this list in
// dbarts's own build, so any drift between them fails dbarts's compile.
// ---------------------------------------------------------------------------
#define DBARTS_C_API_LIST(X) \
  X(int, dbarts_apiMajorVersion, (void), ()) \
  X(int, dbarts_apiMinorVersion, (void), ()) \
  X(uint64_t, dbarts_apiHash, (void), ()) \
  X(void, dbarts_sampler_destroy, (dbarts_sampler* sampler), (sampler)) \
  X(void, dbarts_sampler_run, \
    (dbarts_sampler* sampler, size_t numBurnIn, size_t numSamples, \
     dbarts_results* results), \
    (sampler, numBurnIn, numSamples, results)) \
  X(void, dbarts_sampler_sampleTreesFromPrior, (dbarts_sampler* sampler), \
    (sampler)) \
  X(void, dbarts_sampler_setDrawCallback, \
    (dbarts_sampler* sampler, dbarts_draw_callback fn, void* context, \
     unsigned int channels), \
    (sampler, fn, context, channels)) \
  X(int, dbarts_sampler_setSweepHook, \
    (dbarts_sampler* sampler, dbarts_sweep_hook fn, void* context), \
    (sampler, fn, context)) \
  X(int, dbarts_sampler_setResponse, \
    (dbarts_sampler* sampler, const double* y, int updateScale), \
    (sampler, y, updateScale)) \
  X(int, dbarts_sampler_setOffset, \
    (dbarts_sampler* sampler, const double* offset, int updateScale), \
    (sampler, offset, updateScale)) \
  X(int, dbarts_sampler_setSigma, \
    (dbarts_sampler* sampler, double sigma), (sampler, sigma)) \
  X(int, dbarts_sampler_getLatents, \
    (const dbarts_sampler* sampler, double* out), (sampler, out)) \
  X(int, dbarts_sampler_predict, \
    (dbarts_sampler* sampler, const dbarts_predictor_source* xTest, \
     const double* offsetTest, size_t numThreads, double* out), \
    (sampler, xTest, offsetTest, numThreads, out)) \
  X(void, dbarts_sampler_setTreeStorage, \
    (dbarts_sampler* sampler, int keepTrees, size_t numSamplesToStore), \
    (sampler, keepTrees, numSamplesToStore)) \
  X(void, dbarts_sampler_printTrees, \
    (dbarts_sampler* sampler, size_t forest, const size_t* chainIndices, \
     size_t numChainIndices, const size_t* sampleIndices, \
     size_t numSampleIndices, const size_t* treeIndices, \
     size_t numTreeIndices, int useLiveTrees), \
    (sampler, forest, chainIndices, numChainIndices, sampleIndices, \
     numSampleIndices, treeIndices, numTreeIndices, useLiveTrees)) \
  X(void, dbarts_sampler_setNumThreads, \
    (dbarts_sampler* sampler, size_t numThreads), (sampler, numThreads)) \
  X(void, dbarts_sampler_setVerbose, \
    (dbarts_sampler* sampler, int verbose, size_t printEvery), \
    (sampler, verbose, printEvery)) \
  X(size_t, dbarts_sampler_numObservations, (const dbarts_sampler* sampler), \
    (sampler)) \
  X(size_t, dbarts_sampler_numPredictors, (const dbarts_sampler* sampler), \
    (sampler)) \
  X(size_t, dbarts_sampler_numTestObservations, \
    (const dbarts_sampler* sampler), (sampler)) \
  X(size_t, dbarts_sampler_numChains, (const dbarts_sampler* sampler), \
    (sampler)) \
  X(size_t, dbarts_sampler_numTrees, \
    (const dbarts_sampler* sampler, size_t forest), (sampler, forest)) \
  X(size_t, dbarts_sampler_numSavedSamples, (const dbarts_sampler* sampler), \
    (sampler)) \
  X(int, dbarts_sampler_kIsSampled, (const dbarts_sampler* sampler), \
    (sampler)) \
  X(int, dbarts_sampler_usesDart, (const dbarts_sampler* sampler), (sampler)) \
  X(int, dbarts_sampler_family, (const dbarts_sampler* sampler), (sampler)) \
  X(size_t, dbarts_sampler_numFittedValuesPerObservation, \
    (const dbarts_sampler* sampler), (sampler)) \
  X(size_t, dbarts_sampler_numVariableCountForests, \
    (const dbarts_sampler* sampler), (sampler))

/// One stringized "returnType name(parameterList);" per list entry, adjacent
/// string literals that concatenate into the full declaration text the
/// compile-time token hashes.
#define DBARTS_API_STRINGIZE(ret, name, params, args) #ret " " #name #params ";"
#define DBARTS_C_API_DECLS DBARTS_C_API_LIST(DBARTS_API_STRINGIZE)

#ifdef DBARTS_USE_STUBS

// Same-name cached-pointer forwarders generated from the list, one per entry,
// in place of the extern prototypes (the xts inst/include/xtsAPI.h idiom). The
// first call resolves the symbol through R_GetCCallable and caches it in a
// block-scope static; later calls forward directly. A consumer defines
// DBARTS_USE_STUBS to opt in, and then never restates a signature.
#include <R_ext/Error.h>    // Rf_error, raised by the handshake below
#include <R_ext/Rdynload.h> // R_GetCCallable, DL_FUNC

/// The ABI handshake, enforced. Every stub runs this once, on the resolution
/// branch it already has, so it covers every path a stubs consumer can take
/// into the library and costs nothing after the first call of each entry
/// point. The default check is major-equality with a minor floor, resolving
/// dbarts_apiMajorVersion and dbarts_apiMinorVersion raw (calling the stubs
/// would re-enter this function). A consumer that also defines
/// DBARTS_REQUIRE_EXACT_ABI before including this header gets the exact-ABI
/// token checked too, resolved the same raw way: a header the installed
/// dbarts does not carry has the wrong struct layouts, enumerator values and
/// signatures inlined here, so it raises through the same R error path a
/// failed R_GetCCallable resolution takes rather than reading fields the
/// library never wrote. A consumer that wants to negotiate on the
/// major/minor handshake instead of failing resolves those two entries by
/// hand.
static inline void dbarts_stub_checkApi(void) {
  static int dbarts_stub_apiChecked = 0;
  int (*majorFn)(void);
  int (*minorFn)(void);
  int major, minor;
  if (dbarts_stub_apiChecked) return;
  majorFn = (int (*)(void)) (void (*)(void))
    R_GetCCallable("dbarts", "dbarts_apiMajorVersion");
  minorFn = (int (*)(void)) (void (*)(void))
    R_GetCCallable("dbarts", "dbarts_apiMinorVersion");
  major = majorFn();
  minor = minorFn();
  if (major != DBARTS_C_API_MAJOR || minor < DBARTS_C_API_MINOR)
    Rf_error("dbarts C API version mismatch: this package was built against "
             "%d.%d, the installed dbarts provides %d.%d; rebuild this "
             "package against the installed dbarts",
             DBARTS_C_API_MAJOR, DBARTS_C_API_MINOR, major, minor);
#ifdef DBARTS_REQUIRE_EXACT_ABI
  {
    uint64_t (*apiHash)(void) = (uint64_t (*)(void)) (void (*)(void))
      R_GetCCallable("dbarts", "dbarts_apiHash");
    uint64_t installed = apiHash();
    if (installed != (uint64_t) DBARTS_C_API_HASH)
      Rf_error("dbarts C ABI mismatch: this package was built against token "
               "0x%016llx, the installed dbarts reports 0x%016llx; rebuild "
               "this package against the installed dbarts",
               (unsigned long long) DBARTS_C_API_HASH,
               (unsigned long long) installed);
  }
#endif
  dbarts_stub_apiChecked = 1;
}

// void-return detection: ISO C forbids `return <expr>;` in a void function, so
// a void stub must forward without `return`. These helpers pick the right body
// from the entry's return type; all are #undef'd right after the expansion so
// none leak into the consumer's macro namespace.
#define DBARTS_CAT(a, b) DBARTS_CAT_(a, b)
#define DBARTS_CAT_(a, b) a##b
#define DBARTS_CHECK_N(x, n, ...) n
#define DBARTS_CHECK(...) DBARTS_CHECK_N(__VA_ARGS__, 0,)
#define DBARTS_PROBE(x) x, 1,
#define DBARTS_VOID_void DBARTS_PROBE(~)
#define DBARTS_IS_VOID(ret) DBARTS_CHECK(DBARTS_CAT(DBARTS_VOID_, ret))
#define DBARTS_IIF(c) DBARTS_CAT(DBARTS_IIF_, c)
#define DBARTS_IIF_0(t, f) f
#define DBARTS_IIF_1(t, f) t

// The resolution retypes DL_FUNC (void *(*)(void)) to the entry's own
// signature through void (*)(void), the universal function-pointer type the
// -Wextra cast diagnostics exempt (gcc -Wcast-function-type, clang
// -Wcast-function-type-mismatch): cast directly, and every consumer
// translation unit warns once per list entry. The round trip is a retype
// only and generates no code.
#define DBARTS_API_STUB(ret, name, params, args) \
  static inline ret name params { \
    static ret (*dbarts_stub_fn) params = NULL; \
    if (dbarts_stub_fn == NULL) { \
      dbarts_stub_checkApi(); \
      dbarts_stub_fn = \
        (ret (*) params) (void (*)(void)) R_GetCCallable("dbarts", #name); \
    } \
    DBARTS_IIF(DBARTS_IS_VOID(ret))(dbarts_stub_fn args;, \
                                    return dbarts_stub_fn args;) \
  }
DBARTS_C_API_LIST(DBARTS_API_STUB)

#undef DBARTS_API_STUB
#undef DBARTS_IIF_1
#undef DBARTS_IIF_0
#undef DBARTS_IIF
#undef DBARTS_IS_VOID
#undef DBARTS_VOID_void
#undef DBARTS_PROBE
#undef DBARTS_CHECK
#undef DBARTS_CHECK_N
#undef DBARTS_CAT_
#undef DBARTS_CAT

#else // !DBARTS_USE_STUBS: the readable, Doxygen-documented prototypes.

/// Returns DBARTS_C_API_MAJOR of the installed package (incompatible-change
/// component of the version; equal to the caller's for a usable library).
int dbarts_apiMajorVersion(void);
/// Returns DBARTS_C_API_MINOR of the installed package (additive component;
/// at least the caller's for a usable library).
int dbarts_apiMinorVersion(void);
/// Returns the installed package's DBARTS_C_API_HASH: the FNV-1a token over
/// the entry-point signatures, the ABI enums' enumerators, and the ABI
/// structs' compiler-reported layout. Equality with
/// the caller's DBARTS_C_API_HASH says the two were built from the same ABI -
/// the lockstep check, and the only runtime signal that moves while the
/// version constants do not. It moves on additive appends as well, so
/// append-compatibility gates on major/minor and structSize instead (see
/// DBARTS_C_API_HASH). A DBARTS_USE_STUBS consumer does not call it directly:
/// the stubs check it on their first resolution only when the consumer
/// defines DBARTS_REQUIRE_EXACT_ABI before including this header.
uint64_t dbarts_apiHash(void);

/// Releases the engine behind the handle EARLY, before the R object that owns
/// it is collected: for a caller that wants a bounded lifetime rather than the
/// collector's. The R object is left in its dead-pointer state, from which its
/// own methods re-create the engine from a stored state or refuse for want of
/// one, so this is a release and not a corruption - but the handle names no
/// sampler afterwards, and passing it to anything else here is the crash a
/// null one is. A second destroy is the one call that is safe: it is a no-op.
void dbarts_sampler_destroy(dbarts_sampler* sampler);

/// Runs numBurnIn discarded then numSamples recorded iterations per chain,
/// recording into results. Set results->structSize before calling; fields whose
/// end offset exceeds it are skipped (never read, never written). Thinning
/// applies within recorded iterations at the rate the control set.
///
/// A null results is legal at any numSamples and records NOTHING: the sweeps
/// still run and the chains advance, which is how a caller advances a sampler
/// it is not reading this round. It is not an error, so a null passed by mistake
/// under a positive numSamples returns cleanly with the caller's buffers
/// untouched.
///
/// A callback registered with dbarts_sampler_setDrawCallback fires once per
/// recorded draw of each chain, whether or not results is null - which is how
/// a caller reduces draws as they are produced instead of materializing them.
/// One that returns nonzero stops the run early and this entry STILL RETURNS
/// NORMALLY, so a caller that registered one discards these buffers on the
/// status its own context carries; the saved trees the run wrote are dropped.
/// One that RAISES an R
/// error instead stops the run and does not return here at all; the conditions
/// under which that is allowed, and what the sampler looks like afterwards,
/// are dbarts_draw_callback's.
///
/// The run polls for R's user interrupt, as the R run does, at sweep
/// boundaries, inside a monotone leaf-order count and inside a sweep's
/// Polya-Gamma latent draws. An interrupt stops the run and, once every worker
/// has joined, RAISES R's interrupt condition (class c("interrupt",
/// "condition"), not an error: try() and error handlers let it through), by a
/// jump that does not return here; calling handlers and on.exit run. The
/// sampler is left in the state a callback's nonzero return leaves: the
/// results of this call are discarded, the saved trees it wrote dropped, and
/// the handle stays valid. The draws that open the sweep are the augmentation
/// variables of a
/// probit, ordinal, logistic, nbinom, Student-t or aft sampler: a stop inside
/// them leaves no tree of that sweep drawn and each latent this sweep's draw
/// or the previous one (a sampled negative-binomial shape's whole refresh put
/// back), which is a valid state to run on from. A stop elsewhere - a
/// multinomial sampler's omega or a coupled forest's glue, both drawn inside
/// the tree loop - can leave the sweep partly done. A caller makes its changes
/// between runs, or inside a run through a sweep hook's chain view, which
/// reaches that chain alone (dbarts_sampler_setSweepHook). An entry without a
/// status called on the sampler from inside the run raises an R error here,
/// naming it, once every chain has joined, with the run's results and saved
/// trees as they would have been; an interrupt is raised in its place.
///
/// A run whose monotone leaf-order counts were slow raises R's
/// dbartsSlowCountWarning at most once per sampler, after the run returns
/// and with nothing of the library's live - a run a callback stopped
/// included, since the counts it made were slow all the same. "Once" is per engine handle: an
/// R-side re-creation from a stored state builds a new one, which may warn
/// once more. A handler that exits on the warning - options(warn = 2),
/// tryCatch(warning = ), a calling handler that stops or invokes a restart -
/// turns it into a jump out of this entry; the run's results are complete
/// and the sampler consistent when it happens.
///
/// A run in which a chain's k grew without bound - under a k prior of
/// infinite scale, a sweep whose leaves were all exactly 0, which leaves k no
/// finite draw - raises R's dbartsKDivergenceWarning, after the run returns
/// and with nothing of the library's live, naming the chains of the run that
/// first reached it. It is raised once per sampler, and again after a run
/// under a changed k prior; a handler that exits on it leaves the results and
/// the sampler as the slow-count warning's does.
///
/// A sweep that leaves a chain's fitted values, sigma, fitted variances or the
/// statistic k is drawn from not finite, or draws a linear leaf at a k too
/// small for its values to be computed accurately, stops the run and, once
/// every chain has joined, raises an R error of class
/// dbartsNonFiniteSweepError, without a call, naming the chain and the sweep.
/// The results of this call are discarded and the saved trees it wrote
/// dropped, as a stop drops them. Each chain holds what its last sweep drew,
/// with k and the DART weights as that sweep found them, and the handle stays
/// valid; a later run starts from there.
///
/// No error raised under this call strands anything the library owns: the
/// callback's jump is caught at the callback, an engine failure travels out as
/// a C++ exception and becomes an R error only at this boundary, once its
/// unwind has run, and this entry's own refusals are raised where it holds
/// nothing. An allocation that fails inside a sweep raises an error and leaves
/// each chain's fits re-summed from its trees, so the sampler runs on from
/// there, with the saved trees the run wrote dropped as a stop drops them.
void dbarts_sampler_run(dbarts_sampler* sampler, size_t numBurnIn,
                        size_t numSamples, dbarts_results* results);
void dbarts_sampler_sampleTreesFromPrior(dbarts_sampler* sampler);

/// Registers a per-draw observer, or clears one with a null fn. fn and context
/// are COPIED into the sampler on the copy-on-set rule above and stay in force
/// for every later dbarts_sampler_run until the next call here; a second
/// registration REPLACES both, and clearing drops the context with the
/// function. Nothing is called through the pointer at registration time, so a
/// wrong one crashes at the first draw of the next run rather than here.
/// context is handed back untouched and may be null; the sampler neither reads
/// nor frees what it points at. The callback fires once per SAVED draw per
/// chain, under the contract dbarts_draw_callback states.
///
/// channels names the channels the callback reads, as dbarts_draw_channel
/// flags or DBARTS_DRAW_ALL. A run computes the channels it stores and the
/// ones named here; a channel neither stored nor named is NULL in the draw and
/// costs the run nothing. channels is copied with fn and cleared with it.
void dbarts_sampler_setDrawCallback(dbarts_sampler* sampler,
                                    dbarts_draw_callback fn, void* context,
                                    unsigned int channels);

/// Registers a per-sweep hook, or clears one with a null fn, on
/// dbarts_sampler_setDrawCallback's rule: fn and context are COPIED into the
/// sampler, stay in force for every later dbarts_sampler_run until the next
/// call here, and nothing is called through fn now. The hook fires on runs
/// through dbarts_sampler_run only, never on the R object's run, under the
/// contract dbarts_sweep_hook states. Registration allocates each chain's
/// offset buffer, so no view operation does.
///
/// A chain's own offset is the larger sampler's state, written again before
/// each sweep: it is not part of a state the R object stores, a copy of the
/// sampler or the R object's data, which carry the sampler-wide offset, and
/// neither is the hook. Clearing puts every chain back on the sampler-wide
/// offset. While a chain holds its own, a call that re-derives the response
/// transform from the offsets in force - dbarts_sampler_setResponse with
/// updateScale, or the R object's setResponse, setWeights or setActiveRows
/// with updateScale = TRUE - is refused with an error, since no one transform
/// fits chains on different offsets; dbarts_sampler_setOffset, which hands
/// every chain one offset, is not.
///
/// A CAPABILITY STATUS: 1, or 0, registering and clearing nothing, on a
/// sampler where a chain's offset can never be written, the coupling whose
/// dbarts_sampler_setOffset answers 0 whatever its arguments.
int dbarts_sampler_setSweepHook(dbarts_sampler* sampler,
                                dbarts_sweep_hook fn, void* context);

/// y has numObservations values, which must be finite and lie in the family's
/// support: 0/1 for probit and logistic, an integer category index in
/// [0, K - 1] for ordinal (counted from 0 here, as every category code in this
/// header is; R's $setResponse counts them from 1), a non-negative integer
/// count no larger than 1e6 for nbinom
/// (the shape grid's count histogram is sized from the largest count, so
/// a larger one allocates without bound). A non-finite or out-of-support value
/// is an error, as it is at creation; gaussian and aft (log survival times)
/// constrain nothing beyond finiteness. updateScale re-derives the internal
/// response transform from the new response, as dbarts_sampler_setOffset's
/// argument does (gaussian and nbinom); pass false once burned in so fits stay
/// comparable. true is refused on any multi-forest sampler, at any forest
/// count, whose per-forest leaf
/// calibrations are stated against the transform it was built with; on a
/// heteroscedastic sampler it restates the variance forest on the new transform
/// as well. true is also refused, whatever y holds, on a sampler with gp leaves
/// that holds saved draws and a response scale (gaussian, Student-t, aft and
/// nbinom), which replay only under the transform they were drawn with; a
/// probit, logistic or ordinal sampler has no scale to re-derive and takes it.
/// The swap itself is refused outright on a coupling that caches
/// per-forest state across sweeps rather than re-deriving it. COPIED, on the
/// copy-on-set rule above: the caller's y is free on return.
///
/// updateScale reads the rows in the likelihood, those of positive weight
/// that no mask switches off, each counted once.
///
/// Returns a dbarts_swap_status. 0 is the CAPABILITY STATUS, touching nothing
/// where the coupling admits no response conduit at all; 1 is a swap. 2 is a
/// swap that asked for updateScale on a sampler with a row out of the
/// likelihood whose rows in hold fewer than two distinct values of the
/// response less the offset (of the count, for nbinom): there is too little
/// to derive a transform from, so the transform and the count center in
/// force were kept and the swap made as with updateScale false. Nothing is
/// raised for it. A constant response with every row in answers 1, and takes
/// the window of width 1 about its value. The updateScale refusals above are
/// the other channel and raise.
int dbarts_sampler_setResponse(dbarts_sampler* sampler, const double* y,
                               int updateScale);
/// offset has numObservations finite values or is null to remove; a non-finite
/// value is an error, as it is at setResponse. updateScale re-derives the
/// internal response transform from the offset-adjusted response (gaussian and
/// nbinom); pass false once burned in so fits stay comparable. A
/// multi-forest sampler, at any forest count, refuses true (see setResponse),
/// as does a sampler with gp leaves that holds saved draws and a response
/// scale, whatever the offset. COPIED, on the copy-on-set rule above: the
/// caller's offset is free on return.
///
/// Returns a dbarts_swap_status on dbarts_sampler_setResponse's rule: 0, the
/// CAPABILITY STATUS, where the coupling carries no offset at all; 1 on a
/// swap; 2 on a swap whose updateScale found too little to read among the
/// rows in the likelihood and kept the transform and count center in force.
int dbarts_sampler_setOffset(dbarts_sampler* sampler, const double* offset,
                             int updateScale);
/// Holds the residual standard deviation at sigma (original response scale)
/// until the next call or gaussian draw; the Gibbs conditioning hook. Only a
/// sampler that HAS a residual sd to set takes it: gaussian (Student-t
/// included) and aft. The fixed-unit-scale families (probit, logistic, ordinal,
/// nbinom) pin it at 1 by their own definition and a heteroscedastic sampler's
/// variance forest owns it row by row, so both refuse rather than accept a
/// value nothing would read - read dbarts_sampler_family before calling on a
/// sampler whose family the caller did not choose. A heteroscedastic sampler
/// answers DBARTS_FAMILY_GAUSSIAN and is still refused here, so the accessor
/// does not by itself predict this refusal - but the return value does,
/// without unwinding.
///
/// A CAPABILITY STATUS: 1 on a write, 0 touching nothing on either pinned
/// case. A sigma that is not finite and positive is the other channel and
/// raises.
int dbarts_sampler_setSigma(dbarts_sampler* sampler, double sigma);
/// Copies the augmentation variable (numObservations x numChains) into out.
/// Returns 1, or 0 without touching out when the family augments nothing - a
/// plain gaussian response, and a multinomial one.
///
/// After a run these are the values the last sweep's trees were drawn from:
/// each sweep draws them first, after any change made since the previous
/// sweep and before its trees. Between a setter and the next run they are the
/// values from before the setter, except that a new data object starts them
/// as creation does (an ordinal or nbinom sampler from the kept cutpoints or
/// shape) and an aft response leaves a censored row at its new bound; the next
/// sweep draws them afresh. A draw callback reads them per draw, in
/// dbarts_draw's latents.
///
/// WHAT the variable is depends on the family and is not uniform. A LOCATION,
/// on the sampler's own latent scale, for probit (the truncated normal z),
/// ordinal (the same z under the ordinal thresholds) and aft (the imputed log
/// survival time): the code driving the sampler regresses on these directly. A PRECISION, one per
/// observation, for logistic and nbinom (the Polya-Gamma omega) and for a
/// Student-t residual distribution (the scale-mixing lambda): these WEIGHT a
/// working response and are not on the response scale at all. Note the last
/// case - a sampler whose family is gaussian but whose residual distribution
/// is Student-t DOES report latents, and they are precisions.
///
/// out is written, never read; nothing is retained.
int dbarts_sampler_getLatents(const dbarts_sampler* sampler, double* out);

/// Fits for new data on the original response scale (binary families give
/// the latent scale, nbinom the log mean), from a borrowed source declaring
/// numPredictors columns over the rows to predict. With tree storage out is
/// xTest->numRows x F x numSavedSamples x numChains from the saved trees;
/// without, xTest->numRows x F x numChains from the live trees, F being
/// dbarts_sampler_numFittedValuesPerObservation (category probabilities on
/// multinomial). The saved draws come out OLDEST FIRST - the
/// numSavedSamples most recent recorded draws, however many runs recorded
/// them - so the draw axis is chronological and pairs with the run channels
/// that recorded it, and a store the sampler has recorded nothing into is
/// refused rather than answered from its unwritten slots. offsetTest, when
/// non-null and F is 1, has xTest->numRows values added to every sample's
/// fits. When F > 1 it is xTest->numRows x F, column-major, entering before
/// the softmax as R's offset matrix does; every entry must be finite, and a
/// null one raises when the sampler carries a train or test category offset
/// set from R, whose rows are not the predicted rows (an all-zero matrix
/// asks for the offset-free surface). A CSC-backed source routes its rows resident, without
/// a dense materialization. Refused on any sampler whose blend is undefined -
/// the predicate is the blend, not the forest count - which is a fixed
/// property of how the sampler was built, so test it once at setup; a caller
/// driving such a model reads its forests through the R methods on the object
/// the handle came from.
/// numThreads is a PER-CALL override that does not persist: 0 means the
/// sampler's own count (dbarts_sampler_setNumThreads), and a resolved count
/// below 1 - including a sampler whose own count was set to 0 - is treated as
/// 1. The replay is bitwise identical at every value: the work is partitioned
/// by (chain, draw), each partition owning its output range whole, and nothing
/// is reduced across threads.
///
/// A CAPABILITY STATUS: 1 with out written, or 0 leaving out untouched where
/// the sampler's blend is undefined. An empty tree store and every source
/// refusal are the other channel and raise.
int dbarts_sampler_predict(dbarts_sampler* sampler,
                           const dbarts_predictor_source* xTest,
                           const double* offsetTest, size_t numThreads,
                           double* out);

/// Turns saved-tree storage on or off; numSamplesToStore sizes the buffer
/// when on. Turn on for recorded iterations to predict from them later.
/// Changing either discards what the store held: its recorded-draw count
/// returns to 0. A capacity too large to allocate raises, leaving the store
/// and its draws as they were. The R object's control does not record this
/// setting, but a state the R object stores carries the store, and a
/// re-creation from that state takes its capacity.
void dbarts_sampler_setTreeStorage(dbarts_sampler* sampler, int keepTrees,
                                   size_t numSamplesToStore);
/// Prints forest number forest's trees to R's console: pre-order, one line a
/// node, a split's variable counted from 1 as getTrees' var is (a leaf prints
/// no variable), a live tree's cut number counted from 1 as its place in the
/// variable's cut points, and leaf values on the engine's internal response
/// scale. The indices this function takes are 0-based. Saved trees are read
/// unless useLiveTrees, which ignores sampleIndices; sampleIndices otherwise address
/// RECORDED DRAWS on dbarts_sampler_predict's oldest-first axis, in
/// [0, dbarts_sampler_numSavedSamples), not store slots. Carries no status: an
/// out-of-range forest, chain, sample or tree number is recoverable and
/// raises.
void dbarts_sampler_printTrees(dbarts_sampler* sampler, size_t forest,
                               const size_t* chainIndices,
                               size_t numChainIndices,
                               const size_t* sampleIndices,
                               size_t numSampleIndices,
                               const size_t* treeIndices,
                               size_t numTreeIndices, int useLiveTrees);

void dbarts_sampler_setNumThreads(dbarts_sampler* sampler, size_t numThreads);
/// printEvery counts kept iterations between progress lines and must be at
/// least 1, verbose or not; 0 is an error rather than "never print".
void dbarts_sampler_setVerbose(dbarts_sampler* sampler, int verbose,
                               size_t printEvery);

size_t dbarts_sampler_numObservations(const dbarts_sampler* sampler);
size_t dbarts_sampler_numPredictors(const dbarts_sampler* sampler);
size_t dbarts_sampler_numTestObservations(const dbarts_sampler* sampler);
size_t dbarts_sampler_numChains(const dbarts_sampler* sampler);
/// Forest number forest's tree count; an index past the sampler's last forest
/// is an error, since a size_t probe carries no refusal a caller could tell
/// from a legitimate answer.
size_t dbarts_sampler_numTrees(const dbarts_sampler* sampler, size_t forest);
/// The recorded draws the saved-tree store holds - 0 without tree storage,
/// and 0 until a run records into it. The sample count predict produces and
/// the bound on printTrees' sample indices. It stops at the
/// buffer size: the store is circular, so a longer run keeps the most recent
/// draws. A run that stops early - a callback's stop or raise, an interrupt,
/// an error - drops the draws it wrote, and this counts the earlier runs'
/// draws it did not overwrite.
size_t dbarts_sampler_numSavedSamples(const dbarts_sampler* sampler);
/// 1 when a run writes results.k: the reported forest, or a group of forests
/// sharing a prior total, draws k under the model as it now stands. An R-side
/// setLeafPrior, setModel or setForest can change it between runs; a caller
/// that changes the leaf prior from R re-reads it before sizing results.k. A
/// VALUE.
int dbarts_sampler_kIsSampled(const dbarts_sampler* sampler);
int dbarts_sampler_usesDart(const dbarts_sampler* sampler);
/// The dbarts_family this sampler was built with, or the one creation
/// resolved DBARTS_FAMILY_AUTO to: never AUTO (creation always resolves it)
/// and never STUDENT (a Student-t residual sampler's family IS gaussian).
/// Total over every sampler any construction path can build:
/// DBARTS_FAMILY_MULTINOMIAL on a K-forest softmax coupling, the matching
/// enumerator otherwise.
int dbarts_sampler_family(const dbarts_sampler* sampler);
/// The fitted values a draw carries per observation: K, the category count,
/// on a multinomial sampler, and 1 on every other. A VALUE, never 0.
/// dbarts_sampler_run's train and test, and dbarts_sampler_predict's out, are
/// observations x this x draws x chains.
size_t dbarts_sampler_numFittedValuesPerObservation(
  const dbarts_sampler* sampler);
/// The sets of split counts a run writes per draw, one per forest that keeps
/// them: K on multinomial, the mean-forest count on an amplitude-coupled
/// model (2 on BCF), 1 elsewhere (a variance forest keeps none). A VALUE,
/// never 0. dbarts_results' varcount is numPredictors x this x draws x chains.
size_t dbarts_sampler_numVariableCountForests(const dbarts_sampler* sampler);

#endif // DBARTS_USE_STUBS

#ifdef __cplusplus
}

/// A compiled fit callback: a C++ function that bart() and a dbartsSampler's
/// run take from R as `callback`, with the count of values it writes at each
/// draw as `n.callback.values` and the channels it reads as
/// `callback.channels`. It is called at every kept draw of every chain, on the
/// thread that runs the chain, and writes the draw's values to result.values,
/// which the fit keeps per chain and draw. It takes references, the form
/// RcppXPtrUtils::cppXPtr() compiles (its argument list admits no pointer), so
/// it is C++ with C++ linkage:
/// \code
///   int f(const dbarts_draw& draw, dbarts_draw_result& result)
/// \endcode
///
/// THE POINTER. R takes the function as an external pointer built in one of
/// two ways: RcppXPtrUtils::cppXPtr(code, depends = "dbarts", includes =
/// "#include <dbarts/dbarts.h>"), whose recorded types dbarts reads, or
/// dbarts_makeFitCallbackPointer below, in the caller's own sourceCpp code or
/// package, whose tag carries this header's DBARTS_C_API_MAJOR. dbarts refuses
/// any other pointer.
///
/// THE DRAW is the one a dbarts_draw_callback sees, with chainIndex and
/// drawIndex counted from 0 and drawIndex over the kept draws of the fit, or
/// of the sampler's run. A channel is non-NULL where the fit stores it or
/// callback.channels names it (dbarts_draw's PRESENCE AND ABSENCE).
/// DBARTS_DRAW_HAS takes a pointer, so a callback holding the reference writes
/// DBARTS_DRAW_HAS(&draw, latents).
///
/// THE CONTRACT. No R of any kind, at any thread count: no allocation, no
/// printing, no error, no random numbers, no interrupt check, and no Rcpp type
/// that holds an R object. Calls for different chains may run at once and
/// dbarts takes no lock around them: shared state reached through the context
/// synchronizes itself, while writes to result.values need none. Calls within
/// one chain come in draw order.
///
/// RETURN. 0 continues and a negative value reports the callback's failure;
/// positive values are reserved for a later meaning. For now either nonzero
/// value stops every chain, and the fit returns nothing and raises one R error
/// naming the chain, the draw (both from 1) and the value. No C++ exception
/// should escape: catch it inside the body, since cppXPtr's form admits no
/// noexcept, and return a negative value. dbarts catches one that escapes and
/// raises its what() the same way, but an exception need not unwind across
/// separately built libraries on every platform.
///
/// LIFETIME. The pointer holds the address of a function in the library that
/// defines it, so it is valid only while that library stays loaded: create it
/// in the session that fits, right before the fit, and restart R after
/// reinstalling dbarts. A fit does not keep it, and a pointer restored from a
/// saved session points nowhere and is refused.
#define DBARTS_FIT_CALLBACK_TYPEDEF(ret, name, params) \
  typedef ret (*name) params;
DBARTS_FIT_CALLBACK_TYPE(DBARTS_FIT_CALLBACK_TYPEDEF)
#undef DBARTS_FIT_CALLBACK_TYPEDEF
#endif // __cplusplus

/// The tag of a pointer from dbarts_makeFitCallbackPointer: the prefix, then
/// the DBARTS_C_API_MAJOR it was built against.
#define DBARTS_FIT_CALLBACK_TAG_PREFIX "dbarts_fit_callback "
#define DBARTS_FIT_CALLBACK_STRINGIZE_(x) #x
#define DBARTS_FIT_CALLBACK_STRINGIZE(x) DBARTS_FIT_CALLBACK_STRINGIZE_(x)
#define DBARTS_FIT_CALLBACK_TAG \
  DBARTS_FIT_CALLBACK_TAG_PREFIX \
  DBARTS_FIT_CALLBACK_STRINGIZE(DBARTS_C_API_MAJOR)

#if defined(__cplusplus) && defined(R_INTERNALS_H_)
#include <string.h> // memcpy

/// The external pointer to pass as `callback` for a function cppXPtr does not
/// build: \p callback, tagged with this header's major version. \p context is
/// an external pointer, which the result keeps alive and whose address the
/// callback receives as result.context, or R_NilValue for a NULL context; any
/// other context stops the fit with an error naming its type. As
/// a pointer from cppXPtr does, the result points at a copy of the function's
/// address, held here in R's memory beside the context, so no finalizer runs
/// in the library that defines the callback. Include R's headers (Rcpp.h,
/// say) before this one to have it.
static inline SEXP dbarts_makeFitCallbackPointer(dbarts_fit_callback callback,
                                                 SEXP context) {
  SEXP address = PROTECT(Rf_allocVector(RAWSXP, sizeof(dbarts_fit_callback)));
  memcpy(RAW(address), &callback, sizeof(dbarts_fit_callback));
  SEXP held = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(held, 0, address);
  SET_VECTOR_ELT(held, 1, context);
  SEXP result = R_MakeExternalPtr(RAW(address),
                                  Rf_install(DBARTS_FIT_CALLBACK_TAG), held);
  UNPROTECT(2);
  return result;
}
#endif

#endif // DBARTS_DBARTS_H
