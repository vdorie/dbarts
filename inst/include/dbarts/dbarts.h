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
/// header. The interface only ever grows: names and signatures below are stable
/// and function additions arrive under new names (a minor bump), while
/// dbarts_results grows in place by appending fields - its leading structSize
/// keeps callers compiled against an older layout safe, and the caller-filled
/// structs below (dbarts_predictor_source and dbarts_sampler_spec) carry the
/// same leading member for the same reason, in the other direction. So does
/// dbarts_sampler_info, whose facts the library writes.
///
/// Contracts common to all entry points:
/// - Validation is deliberately partial: consumers are compiled packages, so
///   what an entry checks is what the sampler's own state or the caller's
///   buffers depend on - a struct's structSize, a source's declared shape, a
///   non-finite response or offset value (for test rows an infinite offset is
///   taken, as dbarts_sampler_setTestOffset says, but for a multinomial
///   sampler's in dbarts_sampler_predict, which is refused), a response value
///   outside its family's support, a categorical code the sampler does not hold,
///   an index past its range. What is NOT checked is the plain pointer: the
///   sampler handle, an output buffer, and a required input vector are
///   dereferenced as handed, so a null (or destroyed, or short) one crashes
///   rather than failing. The one exception is dbarts_sampler_destroy, which
///   takes NULL.
/// - STATUSES. Every entry that can fail returns a dbarts_status: zero
///   is success, a positive value a success with a note, and a negative value a
///   failure. A failed call has changed nothing unless its own text says so,
///   and dbarts_lastErrorMessage says what went wrong; dbarts_statusString
///   gives a status's fixed words. Codes may be added in a later minor version,
///   so test the sign, and treat a negative value you do not know as a failure.
///   One note asks for more than its sign says: after DBARTS_STOPPED the
///   results of the run are to be discarded, as they are after a failure. The
///   stubs below ask the compiler to warn where a status is not looked at, that
///   of dbarts_sampler_destroy excepted.
///   No entry raises an R error and no C++ exception leaves one. Two things can
///   still jump through a caller's frames, both under R and out of
///   dbarts_sampler_run alone: an R error a draw callback raises itself, and a
///   warning after the run that the session turns into an error. A package that
///   wants R errors wraps each call in DBARTS_R_CHECK, which the stubs below
///   bring.
/// - UNSUPPORTED AND INVALID. DBARTS_UNSUPPORTED says the sampler can never do
///   this, whatever the arguments: a fixed property of how it was built, so a
///   caller that did not build the sampler asks once and remembers.
///   DBARTS_INVALID_ARGUMENT says this call is wrong and another might not be:
///   a value outside a family's support, a source whose declared shape
///   disagrees, a malformed struct.
/// - DURING A RUN. An entry called on a sampler during that sampler's own run,
///   as from its sweep hook or draw callback, returns DBARTS_INVALID_ARGUMENT
///   and changes nothing, on any thread, but for dbarts_sampler_getInfo, which
///   answers its hook and callbacks with the facts as the run found them
///   (numSavedSamples in dbarts_sampler_info says what that means for the
///   draws). A thread the run does not call from may not call even that until
///   the run returns, as THREADS says. A hook changes its own chain through its
///   chain view. A package that uses the stubs makes the first call of each
///   one its hook uses before the run (THREADS).
/// - Where an entry names a forest, forest is the argument after the sampler:
///   a 0-based index over the sampler's own forests, qualifying every argument
///   after it - a tree index list is read against THAT forest's tree count.
///   0 is the only index a single-forest sampler has, and
///   dbarts_sampler_getInfo reports the counts of both.
/// - RANDOM NUMBERS. The functions that draw (dbarts_sampler_run,
///   dbarts_sampler_sampleTreesFromPrior) draw from the sampler's own
///   per-chain generators, never from R's stream, so they need no
///   GetRNGstate/PutRNGstate bracket.
/// - THREADS. A sampler is used by one thread at a time; different samplers may
///   be used at once from different threads. Under R, dbarts_sampler_run,
///   dbarts_sampler_sampleTreesFromPrior and dbarts_sampler_printTrees are
///   called on the main R thread alone, since they check for an interrupt, warn
///   or print through R; every other entry may be called on any thread, and
///   dbarts_sampler_predict checks for an interrupt on the main R thread only. A
///   stub's first call, which finds its entry through R, is made on the main R
///   thread whichever entry it is. A chain view's operations
///   (dbarts_chain_view) are called on the thread that runs the hook they are
///   handed to. A run uses the thread that calls it and, where numThreads asks
///   for more, threads of the sampler's own. Those start at the first run that
///   needs them and are kept, idle between runs, until the sampler is destroyed
///   or dbarts_sampler_setNumThreads asks for fewer.
/// - THE HANDLE. A dbarts_sampler* comes from one of two places.
///   dbarts_sampler_create makes one from a dbarts_sampler_spec, and its caller
///   owns it: it lives until dbarts_sampler_destroy frees it. Or it is the
///   address stored in an R dbartsSampler object's external pointer, which a
///   consumer builds from R and reads with R_ExternalPtrAddr in its own code.
///   dbarts() takes a formula or a matrix, not a model object, so a consumer
///   starting from its own already-built (control, model, data) triple
///   (dbartsSpec() resolves one without constructing a sampler) builds the
///   sampler with methods::new("dbartsSampler", control, model, data) and reads
///   the handle back with that object's $getPointer(). That handle is valid
///   until the R object is garbage collected or REPLACES its pointer, which the
///   object does whenever it re-creates its engine from a stored state, so
///   re-read the handle after any R-side restore and keep the R object
///   reachable for as long as you hold one. A change made through R that runs
///   out of memory may release the engine, as its error then says: a handle
///   kept from before is dead, and whatever was set here since the R object
///   last read its data is lost. What this header does not reach -
///   models of several forests, the predictor and weight changes, the state
///   round trip, tree extraction - is an R method on that same object, and the
///   two views drive one engine; a sampler made by dbarts_sampler_create has
///   the entries of this header alone.
/// - COPY-ON-SET. dbarts_sampler_setResponse, dbarts_sampler_setOffset and
///   dbarts_sampler_setTestOffset COPY into buffers the sampler owns and
///   allocated at creation: the caller's array is free the moment the call
///   returns, and neither storing the copy nor what a family derives from the
///   values allocates. (Changing the observation count or the test row count is
///   an R-side conduit, and it is the one thing that resizes those buffers.) The
///   copy is what the caller conditions on, so a value changed by writing
///   through the array afterwards is not seen at all - call the setter again.
///   While the engine lives, the R object shows the values set here from its
///   next read: its data, their model frame, a copy and a save made after its
///   $storeState() all hold them.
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
/// It folds, in fixed order: the stringized DBARTS_C_API_LIST and
/// DBARTS_C_API_R_LIST signatures (return types, names, parameter lists), the
/// ABI enums' enumerator names and values, the statuses' words, the value of
/// DBARTS_DRAW_ALL, the stringized signatures of the three callback types and
/// of the chain view's operations, and the LAYOUT of every struct that crosses
/// the ABI - dbarts_results, dbarts_predictor_source, dbarts_sampler_spec,
/// dbarts_sampler_info, dbarts_forest_info, dbarts_draw, dbarts_chain_view,
/// dbarts_draw_result - as the compiler reports it: each struct's size, and
/// each field's name paired with its offset, both in pointer units so the token
/// is one number on every supported platform. dbarts_draw, dbarts_sampler_spec
/// and dbarts_sampler_info are the exceptions that rule needs: they carry
/// doubles and ints by value, whose offsets in pointer units are not the same
/// number everywhere, so each folds its FIELD COUNT in place of its size and
/// folds its fields by name, declaration position and width instead of by
/// offset where that offset is not one number. So a field appended, removed,
/// reordered or retyped to a different width, a renamed field, and a renumbered
/// or added enumerator all move it. What it still does not see is an in-place
/// type swap of a struct field of the SAME width (double* -> int64_t* under an
/// unchanged name), which moves no offset and no name; that residue is
/// announced to consumers by hand.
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
/// It moves on ADDITIVE changes too, since an append moves a struct's size or
/// its field count: after 1.0-0 such an append bumps DBARTS_C_API_MINOR and
/// re-bakes this token together, so a consumer that wants append-COMPATIBILITY
/// gates on major-equality plus a minor floor (plus each struct's structSize
/// contract) and leaves DBARTS_REQUIRE_EXACT_ABI undefined, reserving hash
/// equality for the lockstep EXACTNESS check.
///
/// A consumer may pre-define DBARTS_C_API_HASH to force a mismatch; nothing
/// but a test of the handshake itself has reason to.
#ifndef DBARTS_C_API_HASH
#  define DBARTS_C_API_HASH 0x8d233fe11d6ccff5ULL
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

/// Opaque sampler handle: what dbarts_sampler_create makes, or the address in
/// an R dbartsSampler object's external pointer, read with R_ExternalPtrAddr
/// (see THE HANDLE above).
typedef struct dbarts_sampler_t dbarts_sampler;

/// How a call ended. Zero is success, a positive value a success with a note,
/// a negative value a failure; codes may be added in a later minor version, so
/// test the sign.
///
/// OK: done. SCALE_KEPT: dbarts_sampler_setResponse or dbarts_sampler_setOffset
/// made the swap and kept the response transform in force, though the call
/// asked for a new one. STOPPED: a draw callback's or a sweep hook's positive
/// return stopped the run. UNSUPPORTED: this sampler can never do it.
/// INVALID_ARGUMENT: this call is wrong, or was made on the sampler during its
/// own run. OUT_OF_MEMORY: an allocation failed, or a size is too large to
/// address. INTERRUPTED: the user, or a time limit, stopped the call.
/// CALLBACK_FAILED: a draw callback or a sweep hook returned a negative value
/// or let a C++ exception out. FAILED: the sampler could not complete the call.
/// NOT_FINITE: a sweep of a run left a fitted value, sigma, a fitted variance
/// or the statistic k is drawn from not finite, or drew a linear leaf at a k
/// too small for its values to be computed accurately.
///
/// Each status carries its words beside its value (dbarts_statusString).
/// Every ABI enum in this file is generated from a list macro, which is also
/// what the compile-time token folds, so an enumerator cannot be added out of
/// the token's sight.
#define DBARTS_STATUS_LIST(X) \
  X(DBARTS_OK, 0, "success") \
  X(DBARTS_SCALE_KEPT, 1, "success; the response transform was kept") \
  X(DBARTS_STOPPED, 2, "stopped by a callback") \
  X(DBARTS_UNSUPPORTED, -1, "not supported by this sampler") \
  X(DBARTS_INVALID_ARGUMENT, -2, "invalid argument") \
  X(DBARTS_OUT_OF_MEMORY, -3, "out of memory") \
  X(DBARTS_INTERRUPTED, -4, "interrupted") \
  X(DBARTS_CALLBACK_FAILED, -5, "a callback failed") \
  X(DBARTS_FAILED, -6, "the sampler could not complete the call") \
  X(DBARTS_NOT_FINITE, -7, \
    "a sweep left values that are not finite or not accurate")
#define DBARTS_STATUS_ENUMERATOR(name, value, words) name = value,
typedef enum { DBARTS_STATUS_LIST(DBARTS_STATUS_ENUMERATOR) } dbarts_status;
#undef DBARTS_STATUS_ENUMERATOR

/// Caller-owned, growable output buffers for dbarts_sampler_run. The caller
/// MUST set structSize to sizeof(dbarts_results) as the caller compiled it;
/// the library fills only fields whose end offset falls within structSize,
/// so a caller built against an older (smaller) header is never written
/// past. A caller built against a newer one may hand a larger struct: a field
/// this library does not know is left as it was, and the run succeeds without a
/// word of it, so point such a field at values that cannot be taken for draws.
/// Fields append monotonically below the marked boundary and never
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
/// that quantity, and a structSize that is unset, 0 or less than the first
/// release's makes dbarts_sampler_run fail rather than silently produce no
/// output. k requires a k
/// hyperprior (dbarts_sampler_info's kIsSampled), varprobs a DART tree prior (its
/// usesDart), shape a count (nbinom) response, and residualDf Student-t errors
/// (its usesStudentResidual); each is left untouched otherwise. k follows the
/// model as it now stands, so a caller that changes the leaf prior from R reads
/// kIsSampled again before sizing it. logLikelihood
/// carries the per-draw training-data log-likelihood on every family; aft
/// reports the log density for events and the
/// log survival tail for right-censored observations. It is
/// NaN-filled wherever the combined per-observation location is not visible to
/// the response model to score - any sampler whose forests combine through
/// amplitudes, at any forest count, and the multinomial softmax - and skipping
/// it (null or absent-by-size) elides its computation, except on a run with a
/// draw callback registered for DBARTS_DRAW_LOG_LIKELIHOOD, which receives it
/// for every saved draw.
/// With F and V dbarts_sampler_info's numFittedValuesPerObservation and
/// numVariableCountForests, observation (or predictor) varies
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
/// forest (usesVarianceForest), which has no single residual scale; k, varprobs, shape and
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
/// caller's buffer.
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
/// numFittedValuesPerObservation (F, as dbarts_sampler_info has it: K on
/// multinomial, 1 on every other model), test the same over
/// numTestObservations, varianceFits and logLikelihood numObservations,
/// varianceTestFits numTestObservations, forestFits numObservations x
/// numForests forest-major, glue the ragged per-forest amplitude vector
/// numAmplitudes long and forest-major, splitProbabilities numPredictors,
/// ordinalThresholds numOrdinalThresholds, latents numObservations, and
/// varcount numPredictors x numVariableCountForests forest-major within the
/// draw (V slabs, as dbarts_sampler_info has it, on either route). Both indices
/// are 0-based, and drawIndex counts the saved draws of THIS run call rather
/// than the sampler's life.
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
  /// dbarts_sampler_getLatents reports them, and at its cost where a row's
  /// shape is large; NULL where the family augments none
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
/// dbarts_sampler_* entry on this sampler but dbarts_sampler_getInfo, the
/// setters and the run included, is refused there, as from a sweep hook (DURING
/// A RUN, above).
///
/// RETURN. 0 continues. A POSITIVE value stops the run on purpose: every chain
/// stops at its next sweep boundary and dbarts_sampler_run returns
/// DBARTS_STOPPED. The results of that call are discarded, and the saved trees
/// it wrote are dropped: the store serves the earlier runs' draws the stopped
/// one did not overwrite, oldest first, and dbarts_sampler_info's
/// numSavedSamples counts them. A NEGATIVE value reports the callback's own
/// failure: the run stops the same way and returns DBARTS_CALLBACK_FAILED, its
/// message naming the chain and the value. When chains return differently, a
/// failure outranks a stop and the lowest failing chain is the one named. A
/// callback that merely disagrees with a draw records so in its context and
/// returns 0.
///
/// CONCURRENCY. Calls for different chains may run CONCURRENTLY, on whichever
/// thread runs each chain, and the engine takes NO lock around the call: one
/// would make every chain wait on the slowest callback, which is the cost this
/// mechanism exists to avoid. A callback touching shared state owns its own
/// synchronization; the discipline that needs none is a write addressed by
/// (chainIndex, drawIndex), disjoint by construction. Calls within one chain
/// are ordered by drawIndex.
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
/// EXCEPTIONS. A C++ exception escaping the callback is caught at the call, on
/// every thread, and ends the run as a negative return does: dbarts_sampler_run
/// returns DBARTS_CALLBACK_FAILED, its message carrying the exception's what().
/// Across separately built C++ runtimes (Windows DLLs, say) an exception may
/// not reach that catch at all, so a C++ consumer catches its own (Rcpp::stop's
/// included) in its wrapper, keeps it in the context, returns -1, and raises it
/// again once the run has returned DBARTS_CALLBACK_FAILED.
///
/// R ERRORS. Under R the callback MAY raise an R error (Rf_error) where it runs
/// on the thread that called dbarts_sampler_run. Every call does in an INLINE
/// run, which is any run with min(numThreads, numChains) <= 1; in another run
/// the calls for some of the chains do, and which those are is not promised.
/// That raise is the one R call the ban above admits, its own allocation
/// included, and it must be R's error jump, not a longjmp to a setjmp of the
/// caller's own. The run stops there, everything the library holds is freed,
/// and the error goes on to R, so dbarts_sampler_run does NOT return. The
/// sampler is left as a stop leaves it and a later run or a destroy is safe.
/// The CALLER's own frames above dbarts_sampler_run are skipped as under any R
/// error, so a caller holding C++ objects there wraps its call in
/// R_UnwindProtect. From any OTHER thread an R error is undefined: a callback
/// that cannot know which thread it is on returns a negative value instead.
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
/// DBARTS_ENUMERATOR is the body emitter the lists below share, #undef'd after
/// the last of them.
#define DBARTS_COLUMN_TYPE_LIST(X) \
  X(DBARTS_COLUMN_ORDINAL, 0) \
  X(DBARTS_COLUMN_CATEGORICAL, 1) \
  X(DBARTS_COLUMN_ORDERED_FACTOR, 2)
#define DBARTS_ENUMERATOR(name, value) name = value,
typedef enum { DBARTS_COLUMN_TYPE_LIST(DBARTS_ENUMERATOR) } dbarts_column_type;

/// A borrowed, self-describing view of predictor values: what
/// dbarts_sampler_predict and a dbarts_sampler_spec take instead of a bare
/// pointer. The caller MUST set structSize to sizeof(dbarts_predictor_source)
/// as it compiled it. Fields append monotonically below the marked boundary and
/// never reorder, by the rules of a dbarts_sampler_spec: the library takes a
/// field past structSize as zero, zero means absent, a source larger than the
/// library's own is refused (DBARTS_UNSUPPORTED) unless every byte past the
/// library's is zero, and one smaller than the first release's, 0 included, is
/// an invalid argument. Nothing here is retained past the call that
/// reads it, but for one case: a sampler created over a compressed-column
/// source keeps reading that source's CSC arrays (dbarts_sampler_spec).
///
/// A NaN is a missing value, of a numeric column or a factor. Every split sends
/// the missing values of its column the way it learned to in training, so a
/// test source or one to predict for may hold them only in a column that had
/// one in the training source; elsewhere it is refused.
///
/// numRows x numColumns is the shape the argument declares of ITSELF, which is
/// what a caller's own width must agree with - the entry refuses a numColumns
/// that disagrees with the sampler rather than reading whatever lies past the
/// caller's matrix.
///
/// Storage is dense, compressed-column (CSC), or a mix. Without a map
/// (columnSources null) every column is dense, column j at column j of
/// denseValues. With one, column j is dense where columnSources[j] >= 0, at
/// that column of denseValues, and CSC column ~columnSources[j] where it is <
/// 0. The CSC triple is the usual (column pointers of length numCscColumns + 1,
/// row indices, values), and a CSC column's absent rows read its declared
/// reference code when the column is categorical, 0 otherwise. The triple's
/// STRUCTURE is trusted, not checked: pointers that start at 0 and never
/// decrease, and row indices strictly ascending within a column in [0,
/// numRows), are the caller's to guarantee; a violation reads out of bounds.
///
/// The dense columns may lie in two blocks, denseValues and the integer
/// denseCodes, and denseChannels then says where each one is. A factor column
/// may be in either, and so may a numeric one whose values are whole numbers.
/// An entry refuses a source whose columnSources or denseChannels names a
/// column past its block's width, numColumns for denseValues, or that leaves
/// NULL a block one of its columns is in.
///
/// columnTypes and categoryCounts describe the view's own typing. A
/// dbarts_sampler_spec's training source is where they are READ, since nothing
/// else says which columns are factors. A test source and
/// dbarts_sampler_predict's take each column's type and category count from the
/// sampler: there the two are checked for well-formedness and otherwise
/// IGNORED. referenceCodes is read by both.
///
/// Value-initialize with DBARTS_PREDICTOR_SOURCE_INIT (sets structSize, zeroes
/// the rest), or build the dense case with dbarts_dense_predictor_source():
///   dbarts_predictor_source x = DBARTS_PREDICTOR_SOURCE_INIT;
typedef struct dbarts_predictor_source_t {
  size_t structSize;              ///< caller sets to sizeof(dbarts_predictor_source)
  size_t numRows;
  size_t numColumns;
  const double* denseValues;      ///< column-major, numRows values a column
  size_t numCscColumns;           ///< CSC columns; 0 when there is no CSC part
  const int32_t* cscColumnPointers; ///< length numCscColumns + 1
  const int32_t* cscRowIndices;
  const double* cscValues;
  const int32_t* columnSources;   ///< NULL = identity; >= 0 dense col; < 0 CSC col ~v
  const int32_t* columnTypes;     ///< dbarts_column_type per column; NULL = all
                                  ///< ordinal
  const uint32_t* categoryCounts; ///< per column, the levels of a factor; 0 or a
                                  ///< NULL array = the largest code plus one
  const int32_t* referenceCodes;  ///< per column; < 0 = declared none
  /// A second column-major block, numDenseCodeColumns columns of numRows int32
  /// codes, for a caller whose factor columns are already integers. INT_MIN
  /// (R's NA_INTEGER) marks a missing one, admitted where a NaN in denseValues
  /// is. Read only through denseChannels.
  const int32_t* denseCodes;
  size_t numDenseCodeColumns;     ///< columns in denseCodes; 0 when there is none
  /// Per column, where a dense one lies: k >= 0 is column k of denseValues, k <
  /// 0 column ~k of denseCodes. The two blocks are numbered apart, so each may
  /// hold just the columns it serves; an entry for a CSC column is not read,
  /// and columnSources then says only which columns are CSC ones. NULL puts
  /// every dense column in denseValues, where columnSources has it.
  const int32_t* denseChannels;
  /* 1.0-0 field boundary: appends go below, never above. */
} dbarts_predictor_source;

/// Value-initializer: sets structSize (the leading member, offset 0) and zeroes
/// everything else, which reads as "dense block, no map, nothing declared".
#define DBARTS_PREDICTOR_SOURCE_INIT \
  { sizeof(dbarts_predictor_source), 0, 0, NULL, 0, NULL, NULL, NULL, NULL, \
    NULL, NULL, NULL, NULL, 0, NULL }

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
  X(DBARTS_LEAF_LINEAR, 2)
typedef enum { DBARTS_LEAF_MODEL_LIST(DBARTS_ENUMERATOR) } dbarts_leaf_model;

/// The response family a sampler is built with, or (the R side's default)
/// dispatch on the response shape. 1-6 mirror the engine's own family order;
/// 7 and 8 name two cases that order alone cannot carry: STUDENT is a
/// Student-t residual distribution riding a gaussian family
/// (dbarts_sampler_info never reports it - a Student-t sampler's family is
/// GAUSSIAN, with usesStudentResidual 1), and MULTINOMIAL is the K-forest
/// softmax. AUTO likewise never comes back: it is what an R-side specification
/// may ask for, and creation resolves it. So dbarts_sampler_info's family is
/// 1-6 or 8, and dbarts_sampler_spec's takes 1-7.
///
/// Families may be added in a later minor version, each under a new value.
/// Treat a family you do not know as one you do not support.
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
/// counts identical observations, the row standing for that many. A weight of 0
/// leaves its row out of the likelihood under both.
#define DBARTS_WEIGHTS_TYPE_LIST(X) \
  X(DBARTS_WEIGHTS_PRECISION, 1) \
  X(DBARTS_WEIGHTS_FREQUENCY, 2)
typedef enum {
  DBARTS_WEIGHTS_TYPE_LIST(DBARTS_ENUMERATOR)
} dbarts_weights_type;

/// A complete description of a sampler of one forest, every value resolved:
/// the data, the response family, the priors, the run settings and the seeds.
/// The caller MUST set structSize to sizeof(dbarts_sampler_spec) as it
/// compiled it, which DBARTS_SAMPLER_SPEC_INIT does, as does
/// dbarts_sampler_spec_init for code that cannot expand a macro. Samplers of
/// several forests, multinomial ones, and those with leaves other than the
/// constant one are made in R.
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
///   is told. For that check, an appended field leaves no padding behind it at
///   the end of the struct, which no initializer sets: an int is appended with
///   a second one beside it.
/// - A structSize below the first release's, 0 included, is refused
///   (DBARTS_INVALID_ARGUMENT).
/// - numTrees, base and power describe the one forest. A later description of
///   several forests states each forest's own, and these are then not read;
///   the leaf prior's fields keep one meaning, the model's.
/// - family names the likelihood. AUTO is refused (DBARTS_INVALID_ARGUMENT);
///   GAUSSIAN to STUDENT are created; MULTINOMIAL and every larger value are
///   reserved and refused (DBARTS_UNSUPPORTED). No value is ever renumbered.
/// - A field is read only under the families named beside it, a set that may
///   grow and never shrinks. trials is refused outside its families rather than
///   left unread.
///
/// Every pointer is borrowed for the creation alone, with one exception: the
/// CSC arrays of x are not copied, and must outlive the sampler.
typedef struct dbarts_sampler_spec_t {
  size_t structSize; ///< caller sets to sizeof(dbarts_sampler_spec)

  /* the data; n and p are x's rows and columns */
  /// The predictors, whose columnTypes and categoryCounts are read here.
  const dbarts_predictor_source* x;
  /// n responses: numbers under GAUSSIAN and STUDENT, 0 or 1 under PROBIT and
  /// LOGISTIC, the successes under LOGISTIC with trials, log times under AFT,
  /// levels counted from 0 under ORDINAL, counts under NBINOM.
  const double* y;
  const double* trials;         ///< LOGISTIC: n trial counts, NULL for a 0/1 y
  const double* weights;        ///< n of them, or NULL
  int weightsType;              ///< a dbarts_weights_type, read with weights
  const double* offset;         ///< n of them, all finite, or NULL
  const double* survivalStatus; ///< AFT: n of them, 1 an event, 0 censored
  const dbarts_predictor_source* xTest; ///< NULL or 0 rows for no test set
  const double* testOffset;     ///< one per row of xTest, or NULL; infinite is
                                ///< taken (dbarts_sampler_setTestOffset) and
                                ///< NaN refused, as is any where xTest has no
                                ///< rows
  uint32_t numCuts;             ///< the most cuts of every numeric column, 1
                                ///< to 65533
  const uint32_t* maxNumCuts;   ///< p of them in numCuts' place, or NULL
  int useQuantiles;             ///< cut at quantiles rather than evenly

  /* the family */
  int family;             ///< a dbarts_family, GAUSSIAN to STUDENT
  double sigmaEstimate;   ///< GAUSSIAN, STUDENT, AFT: the residual sd at the
                          ///< start, in y's units, finite and positive
  int sigmaIsFixed;       ///< those: hold it there, and read no prior
  double sigmaPriorDf;    ///< those: the chi-squared prior's df, finite and
                          ///< positive
  double sigmaPriorScale; ///< those: qchisq(1 - q, df) / df, q the prior
                          ///< probability that the sd is below sigmaEstimate;
                          ///< 0 or more
  double residualDf;      ///< STUDENT: positive fixes it, 0 estimates it
  size_t numCategories;   ///< ORDINAL: the levels, at least 2
  double shape;           ///< NBINOM: positive fixes it, an infinite one being
                          ///< refused; else estimated

  /* the leaf prior */
  double k;           ///< the prior's sd of the whole fit is nodeScale over k;
                      ///< positive
  double nodeScale;   ///< under GAUSSIAN, STUDENT and AFT on the response,
                      ///< less its offset, scaled to run from -0.5 to 0.5;
                      ///< elsewhere on the latent one
  /// The prior's sd in the response's units in place of nodeScale over k, 0 for
  /// none. With kIsDrawn the sd is drawn instead, starting at namedSd: at 1
  /// under the prior of namedSd over a chi variable of kPriorDf degrees of
  /// freedom, R's normal(sd = invchi(kPriorDf, namedSd)), and at 2 under a
  /// half-t prior, R's normal(sd = halft(kPriorDf, namedSd)); k and
  /// kPriorScale then say nothing.
  double namedSd;
  /// 0 holds k. 1 and 2 draw it, starting at k: 1 under a chi prior, 2 under
  /// the one that makes the prior's sd half-t, for which (k / kPriorScale)^2 is
  /// F(kPriorDf, 1): at a kPriorDf of 1, R's normal(k =
  /// halfcauchy(kPriorScale)).
  int kIsDrawn;
  double kPriorDf;    ///< read with kIsDrawn; finite and positive
  double kPriorScale; ///< read with kIsDrawn; positive, and at a kIsDrawn of 1
                      ///< may be infinite

  /* the tree prior */
  size_t numTrees;    ///< at least 1
  double base, power; ///< a node at depth d splits with probability
                      ///< base / (1 + d)^power: base between 0 and 1, both
                      ///< excluded, and power positive
  /// The probability of a split on each column: p of them, none negative, that
  /// sum to 1 (to 1.5e-8), refused otherwise; NULL for equal ones.
  const double* splitProbabilities;
  /// Draw them instead, under a symmetric Dirichlet prior whose p parameters
  /// sum to alpha, where alpha / (alpha + dartRho) has a Beta(dartA, dartB)
  /// prior. The fields below are read with it.
  int useDart;
  double dartA, dartB;    ///< finite and positive; a smaller dartA favors fewer
                          ///< columns
  double dartRho;         ///< finite and positive, or 0 for p
  double dartAlpha;       ///< alpha, or where dartUpdateAlpha its first value;
                          ///< finite and positive
  int dartUpdateAlpha;    ///< draw alpha
  size_t dartUpdateDelay; ///< iterations before the first draw of them

  /* the run */
  size_t numChains;         ///< at least 1
  size_t numThreads;        ///< the most to use, at least 1: a chain runs on
                            ///< one, and more serve large test data and
                            ///< predictions
  size_t numThin;           ///< keep every numThin-th iteration; at least 1
  int keepTrees;
  size_t numSamplesToStore; ///< draws of trees kept a chain, at least 1 with
                            ///< keepTrees
  int verbose;
  size_t printEvery;        ///< with verbose, kept iterations between lines; at
                            ///< least 1 even without it
  int singlePrecisionResidual; ///< not with linear leaves
  /// Either hasSeed with seed, every value of which is valid and from which
  /// each chain's own is drawn, or chainSeeds, numChains of them used as they
  /// stand; chainSeeds is read first. A description with neither is refused.
  int hasSeed;
  uint32_t seed;
  const uint32_t* chainSeeds;

  /* the engine's limits: the first changes what is proposed, the second the
     time, the memory and the rounding */
  /// A forest grown from its roots tries every way of splitting a categorical
  /// column's levels in two where at most this many, 2 to 30, reach the node,
  /// and past it only the cuts of those levels sorted by their means.
  size_t categoricalExhaustiveCap;
  /// The fraction of rows a compressed sparse column of x stores a value for,
  /// 0 to 1, at or below which the column is kept sparse.
  double sparseDensityThreshold;
  /* The struct ends on a double, so it has no tail padding an appended field
     could fall into. */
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
    /* the engine's limits */ 10, 0.2 }

/// One forest's facts, an element of the array a dbarts_sampler_info names.
/// The element has no size of its own: the info's forestStride states it. Zero
/// an element before the call and a field this library does not know reads 0,
/// which every appended field defines as the absence of what it names.
typedef struct dbarts_forest_info_t {
  size_t numTrees;
  /* 1.0-0 field boundary: appends go below, never above. */
} dbarts_forest_info;

/// Value-initializer for one element.
#define DBARTS_FOREST_INFO_INIT { 0 }

/// What a sampler is and holds, read by dbarts_sampler_getInfo. The caller sets
/// the first four fields, by DBARTS_SAMPLER_INFO_INIT or
/// dbarts_sampler_info_init and, to read forests, by pointing forests at an
/// array; the library writes the others and never those four:
///   dbarts_forest_info forest = DBARTS_FOREST_INFO_INIT;
///   dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
///   info.forests = &forest; info.forestsLength = 1;
///   status = dbarts_sampler_getInfo(sampler, &info);
///
/// A field is written where its end lies within structSize, and an element's
/// where its end lies within forestStride, so a caller built against an older
/// header is never written past. One built against a newer header reads 0, from
/// its own initializer, in a field this library does not know: every appended
/// field defines 0 as what a library without it does.
///
/// Forest f is written at byte f * forestStride of forests, for f below both
/// forestsLength and numForests. An array shorter than numForests is not an
/// error: read numForests and call again with a longer one. With forests NULL
/// or forestsLength 0 no element is written and forestStride is not read.
///
/// Most facts are fixed when the sampler is made. numSavedSamples changes with
/// a run and dbarts_sampler_setTreeStorage. From R, new data change
/// numObservations and numTestObservations, and a new leaf prior kIsSampled.
typedef struct dbarts_sampler_info_t {
  size_t structSize;    ///< caller sets to sizeof(dbarts_sampler_info)
  size_t forestsLength; ///< caller sets: the elements forests has room for
  size_t forestStride;  ///< caller sets to sizeof(dbarts_forest_info)
  dbarts_forest_info* forests; ///< caller sets: an array, or NULL for none
  size_t numObservations;
  size_t numPredictors;
  size_t numTestObservations; ///< 0 without a test set
  size_t numChains;
  /// 1 on most samplers, one for each category on a multinomial one, and 2 or
  /// more on one whose fit combines several: 2 for BCF, the treatment effect's
  /// forest second. A variance forest is not counted.
  size_t numForests;
  /// The draws of trees each chain has stored, which dbarts_sampler_predict
  /// answers for and dbarts_sampler_printTrees' sample indices are bounded by; 0
  /// without tree storage, and until a run stores some. At most the size
  /// dbarts_sampler_setTreeStorage set, past which a run writes over the oldest;
  /// a run that stopped early leaves the earlier runs' draws it did not reach.
  /// During a run, numSavedSamples counts the draws stored before the run; the
  /// run's draws are counted once it returns.
  size_t numSavedSamples;
  /// The fitted values of one observation in a draw: the number of categories
  /// on a multinomial sampler, 1 on every other.
  size_t numFittedValuesPerObservation;
  /// The sets of split counts in a draw, one for each of the numForests.
  size_t numVariableCountForests;
  /// A dbarts_family, never AUTO and never STUDENT: a sampler with Student-t
  /// errors is a GAUSSIAN one with usesStudentResidual 1.
  int family;
  /// 1 where a run draws k, and so writes dbarts_results' k, under the leaf
  /// prior as it stands; 0 where k is fixed.
  int kIsSampled;
  int usesDart; ///< 1 where a run draws the split probabilities (varprobs)
  /// 1 where a forest models the residual variance row by row: a draw's sigma
  /// is NaN, and dbarts_sampler_setSigma and dbarts_sampler_getSigmas answer
  /// DBARTS_UNSUPPORTED.
  int usesVarianceForest;
  /// 1 under Student-t errors, where a run writes residualDf.
  int usesStudentResidual;
  /* 1.0-0 field boundary: appends go below, never above. */
} dbarts_sampler_info;

/// Value-initializer: sets structSize and forestStride to the sizes this header
/// gives them, and everything else to 0.
///   dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
#define DBARTS_SAMPLER_INFO_INIT \
  { sizeof(dbarts_sampler_info), 0, sizeof(dbarts_forest_info), NULL, 0, 0, 0, \
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0 }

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
/// allocate nothing and call no R API. A failed one has touched nothing and
/// leaves no message.
///
/// setOffset copies numObservations values into the chain's own offset, with
/// the response transform held, never re-derived, and the chain draws against
/// it from this sweep on, until the hook writes it again or a sampler-wide
/// offset - dbarts_sampler_setOffset, or the R object's setOffset or setData -
/// puts every chain back on that one. DBARTS_INVALID_ARGUMENT where a value is
/// not finite.
///
/// setSigma holds this chain's residual standard deviation at sigma (original
/// response scale) until its next call or the chain's next draw of it, as
/// dbarts_sampler_setSigma does for every chain. DBARTS_UNSUPPORTED where the
/// model fixes sigma; DBARTS_INVALID_ARGUMENT on a sigma that is not finite and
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
/// no combiner, no variance forest, and a gaussian response with normal
/// errors, a probit response or a logistic response, binary or binomial:
/// properties fixed at creation. DBARTS_INVALID_ARGUMENT, nothing drawn or
/// touched, on a precision negative or not finite, a location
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
  X(dbarts_status, setOffset, (dbarts_chain_view* view, const double* offset)) \
  X(dbarts_status, setSigma, (dbarts_chain_view* view, double sigma)) \
  X(dbarts_status, drawSharedLevelShift, \
    (dbarts_chain_view* view, double precision, double location, \
     double* shift))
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
/// included, on the thread that runs the chain: the calling thread, or in a run
/// of more threads another one. chain is that chain's view. sweepIndex
/// counts this run's sweeps of the chain from 0, (numBurnIn + numSamples)
/// times the thinning rate of them, and isBurnIn is nonzero on the first
/// numBurnIn times the thinning rate. Calls for different chains may run
/// concurrently, as a draw callback's do; calls within one chain are ordered.
///
/// RETURN, by a draw callback's rule: 0 continues, a positive value stops the
/// run on purpose, dbarts_sampler_run returning DBARTS_STOPPED, and a negative
/// value reports the hook's own failure, the run returning
/// DBARTS_CALLBACK_FAILED. A C++ exception that escapes the hook is caught and
/// reported as a draw callback's is.
///
/// NO R CALL OF ANY KIND, on any path, an inline run's included: no allocation,
/// printing, error, random number or interrupt check, so one rule holds at
/// every thread count. The hook touches only its own chain, through the view;
/// every dbarts_sampler_* entry on this sampler but dbarts_sampler_getInfo
/// refuses there (DURING A RUN, above).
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
  X(const char*, dbarts_lastErrorMessage, (void), ()) \
  X(const char*, dbarts_statusString, (int status), (status)) \
  X(dbarts_status, dbarts_sampler_spec_init, \
    (dbarts_sampler_spec* spec, size_t structSize), (spec, structSize)) \
  X(dbarts_status, dbarts_sampler_create, \
    (const dbarts_sampler_spec* spec, dbarts_sampler** sampler), \
    (spec, sampler)) \
  X(dbarts_status, dbarts_sampler_destroy, (dbarts_sampler* sampler), \
    (sampler)) \
  X(dbarts_status, dbarts_sampler_run, \
    (dbarts_sampler* sampler, size_t numBurnIn, size_t numSamples, \
     dbarts_results* results), \
    (sampler, numBurnIn, numSamples, results)) \
  X(dbarts_status, dbarts_sampler_sampleTreesFromPrior, \
    (dbarts_sampler* sampler), (sampler)) \
  X(dbarts_status, dbarts_sampler_setDrawCallback, \
    (dbarts_sampler* sampler, dbarts_draw_callback fn, void* context, \
     unsigned int channels), \
    (sampler, fn, context, channels)) \
  X(dbarts_status, dbarts_sampler_setSweepHook, \
    (dbarts_sampler* sampler, dbarts_sweep_hook fn, void* context), \
    (sampler, fn, context)) \
  X(dbarts_status, dbarts_sampler_setResponse, \
    (dbarts_sampler* sampler, const double* y, int updateScale), \
    (sampler, y, updateScale)) \
  X(dbarts_status, dbarts_sampler_setOffset, \
    (dbarts_sampler* sampler, const double* offset, int updateScale), \
    (sampler, offset, updateScale)) \
  X(dbarts_status, dbarts_sampler_setTestOffset, \
    (dbarts_sampler* sampler, const double* testOffset), \
    (sampler, testOffset)) \
  X(dbarts_status, dbarts_sampler_setSigma, \
    (dbarts_sampler* sampler, double sigma), (sampler, sigma)) \
  X(dbarts_status, dbarts_sampler_getSigmas, \
    (const dbarts_sampler* sampler, double* out), (sampler, out)) \
  X(dbarts_status, dbarts_sampler_getLatents, \
    (const dbarts_sampler* sampler, double* out), (sampler, out)) \
  X(dbarts_status, dbarts_sampler_predict, \
    (dbarts_sampler* sampler, const dbarts_predictor_source* xTest, \
     const double* offsetTest, size_t numThreads, double* out), \
    (sampler, xTest, offsetTest, numThreads, out)) \
  X(dbarts_status, dbarts_sampler_setTreeStorage, \
    (dbarts_sampler* sampler, int keepTrees, size_t numSamplesToStore), \
    (sampler, keepTrees, numSamplesToStore)) \
  X(dbarts_status, dbarts_sampler_printTrees, \
    (dbarts_sampler* sampler, size_t forest, const size_t* chainIndices, \
     size_t numChainIndices, const size_t* sampleIndices, \
     size_t numSampleIndices, const size_t* treeIndices, \
     size_t numTreeIndices, int useLiveTrees), \
    (sampler, forest, chainIndices, numChainIndices, sampleIndices, \
     numSampleIndices, treeIndices, numTreeIndices, useLiveTrees)) \
  X(dbarts_status, dbarts_sampler_setNumThreads, \
    (dbarts_sampler* sampler, size_t numThreads), (sampler, numThreads)) \
  X(dbarts_status, dbarts_sampler_setVerbose, \
    (dbarts_sampler* sampler, int verbose, size_t printEvery), \
    (sampler, verbose, printEvery)) \
  X(dbarts_status, dbarts_sampler_info_init, \
    (dbarts_sampler_info* info, size_t structSize), (info, structSize)) \
  X(dbarts_status, dbarts_sampler_getInfo, \
    (const dbarts_sampler* sampler, dbarts_sampler_info* info), \
    (sampler, info))

/// The entries only the R package has, resolved by the stubs alone and absent
/// from the prototypes below. Raises a negative status as R's error, or for
/// DBARTS_INTERRUPTED as R's interrupt, and does not return; call it through
/// DBARTS_R_CHECK, straight after the call that failed.
#define DBARTS_C_API_R_LIST(X) \
  X(void, dbarts_R_raiseStatus, (dbarts_status status), (status))

/// One stringized "returnType name(parameterList);" per list entry, adjacent
/// string literals that concatenate into the full declaration text the
/// compile-time token hashes.
#define DBARTS_API_STRINGIZE(ret, name, params, args) #ret " " #name #params ";"
#define DBARTS_C_API_DECLS \
  DBARTS_C_API_LIST(DBARTS_API_STRINGIZE) \
  DBARTS_C_API_R_LIST(DBARTS_API_STRINGIZE)

#ifdef DBARTS_USE_STUBS

// Same-name cached-pointer forwarders generated from the list, one per entry,
// in place of the extern prototypes (the xts inst/include/xtsAPI.h idiom). The
// first call resolves the symbol through R_GetCCallable and caches it in a
// block-scope static; later calls forward directly. A consumer defines
// DBARTS_USE_STUBS to opt in, and then never restates a signature.
//
// A stub that returns a dbarts_status carries the compiler's request to look at
// it, so an ignored failure is a warning when the consumer is built: the
// language's own attribute from C++17 and C23 on, the GNU one before them, and
// nothing on a compiler with neither. A status that truly does not matter is
// read and dropped: if (dbarts_sampler_setVerbose(s, 0, 100) < 0) { }.
// dbarts_sampler_destroy alone carries no such request: it is a caller's last
// use of the sampler, often in a finalizer, where a failure leaves nothing to
// do.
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

// The same detection picks out the entries that return a status.
#define DBARTS_STATUS_dbarts_status DBARTS_PROBE(~)
#define DBARTS_IS_STATUS(ret) DBARTS_CHECK(DBARTS_CAT(DBARTS_STATUS_, ret))
// The one entry whose status may be ignored, picked out by its name.
#define DBARTS_IGNORABLE_dbarts_sampler_destroy DBARTS_PROBE(~)
#define DBARTS_IS_IGNORABLE(name) \
  DBARTS_CHECK(DBARTS_CAT(DBARTS_IGNORABLE_, name))
#if (defined(__cplusplus) && __cplusplus >= 201703L) || \
  (defined(__STDC_VERSION__) && __STDC_VERSION__ >= 202311L)
#  define DBARTS_LOOK_AT_RESULT [[nodiscard]]
#elif defined(__GNUC__)
#  define DBARTS_LOOK_AT_RESULT __attribute__((warn_unused_result))
#else
#  define DBARTS_LOOK_AT_RESULT
#endif
#define DBARTS_STUB_MARK(ret, name) \
  DBARTS_IIF(DBARTS_IS_IGNORABLE(name))(, \
    DBARTS_IIF(DBARTS_IS_STATUS(ret))(DBARTS_LOOK_AT_RESULT, ))

// The resolution retypes DL_FUNC (void *(*)(void)) to the entry's own
// signature through void (*)(void), the universal function-pointer type the
// -Wextra cast diagnostics exempt (gcc -Wcast-function-type, clang
// -Wcast-function-type-mismatch): cast directly, and every consumer
// translation unit warns once per list entry. The round trip is a retype
// only and generates no code.
#define DBARTS_API_STUB(ret, name, params, args) \
  DBARTS_STUB_MARK(ret, name) \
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
DBARTS_C_API_R_LIST(DBARTS_API_STUB)

#undef DBARTS_API_STUB
#undef DBARTS_STUB_MARK
#undef DBARTS_LOOK_AT_RESULT
#undef DBARTS_IS_IGNORABLE
#undef DBARTS_IGNORABLE_dbarts_sampler_destroy
#undef DBARTS_IS_STATUS
#undef DBARTS_STATUS_dbarts_status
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

/// Makes \p call, any entry that returns a dbarts_status, and raises a failure
/// as an R error: the message of the call, or the status's words where it left
/// none. An interrupted call raises R's interrupt (or, where a time limit
/// stopped it, that error), and a run that was not finite an error of class
/// dbartsNonFiniteSweepError. A positive status passes, DBARTS_STOPPED among
/// them: only a positive value from a hook or draw callback of the caller's own
/// ends a run so, and a caller with one that returns it reads the run's status
/// itself. The raise jumps through the caller's frames, so use it where Rf_error
/// itself would be safe, on the main R thread.
///   DBARTS_R_CHECK(dbarts_sampler_setOffset(sampler, offset, 0));
#define DBARTS_R_CHECK(call) \
  do { \
    dbarts_status dbarts_status_ = (call); \
    if (dbarts_status_ < 0) dbarts_R_raiseStatus(dbarts_status_); \
  } while (0)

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

/// The message of the last call on this thread that returned a negative status,
/// good until the next one that does; a success leaves it. Empty, never NULL,
/// where that call had nothing to say beyond its status (memory ran out, say)
/// or where none has failed: show dbarts_statusString's words then. A message
/// for DBARTS_INVALID_ARGUMENT or DBARTS_UNSUPPORTED names the entry it is
/// about. One that tells how a run ended names none, so it can be shown to a
/// user as it is. Run-end messages count chains and sweeps from 1; indices
/// count from 0.
const char* dbarts_lastErrorMessage(void);
/// The fixed words of \p status, a static string: "unknown status" for a value
/// this library does not know.
const char* dbarts_statusString(int status);

/// Writes DBARTS_SAMPLER_SPEC_INIT's values into the structSize bytes at spec,
/// for code that cannot expand the macro: structSize is sizeof the struct as
/// the caller compiled it, and is what the spec's own structSize is set to.
/// Bytes past the fields this library knows are zeroed.
dbarts_status dbarts_sampler_spec_init(dbarts_sampler_spec* spec,
                                       size_t structSize);

/// Makes a sampler of what spec describes and writes its handle to sampler, or
/// NULL there where it fails. The handle is the caller's, to free with
/// dbarts_sampler_destroy. The chains stand where dbarts() leaves them, each
/// tree a single leaf, and nothing is run: the first dbarts_sampler_run starts
/// them, with its burn-in.
///
/// Nothing is printed and no R random number is used: the draws are those of
/// the spec's seeds alone, the same as an R sampler's of the same data,
/// settings and seed. DBARTS_INVALID_ARGUMENT names the first value of spec
/// that cannot stand, and DBARTS_UNSUPPORTED a model this library does not make
/// here.
dbarts_status dbarts_sampler_create(const dbarts_sampler_spec* spec,
                                    dbarts_sampler** sampler);

/// Ends a sampler. One made by dbarts_sampler_create is freed whole, and its
/// handle names nothing afterwards: a second destroy is as wrong as a second
/// free().
///
/// On a handle read from an R object this releases the engine EARLY, before the
/// R object that owns it is collected, for a caller that wants a bounded
/// lifetime rather than the collector's. The R object is left in its
/// dead-pointer state, from which its own methods re-create the engine from a
/// stored state or refuse for want of one, so this is a release and not a
/// corruption - but the handle names no sampler afterwards, and passing it to
/// anything else here is the crash a null one is. A second destroy of such a
/// handle does nothing.
///
/// Destroying NULL does nothing. The one failure is a call during the sampler's
/// own run (DURING A RUN), which frees nothing; anywhere else the status may be
/// ignored, and the stubs ask for no look at it.
dbarts_status dbarts_sampler_destroy(dbarts_sampler* sampler);

/// Runs numBurnIn discarded then numSamples recorded iterations per chain,
/// recording into results. Set results->structSize before calling; fields whose
/// end offset exceeds it are skipped (never read, never written). Thinning
/// applies within recorded iterations at the rate the control set.
///
/// A null results is legal at any numSamples and records NOTHING: the sweeps
/// still run and the chains advance, which is how a caller advances a sampler
/// it is not reading this round. So a null passed by mistake under a positive
/// numSamples succeeds with the caller's buffers untouched.
///
/// A callback registered with dbarts_sampler_setDrawCallback fires once per
/// recorded draw of each chain, whether or not results is null - which is how
/// a caller reduces draws as they are produced instead of materializing them.
///
/// ENDINGS. A run that does not return DBARTS_OK has stopped every chain before
/// it returns. The results of the call are to be discarded, the saved trees it
/// wrote are dropped (the store serves the earlier runs' draws it did not
/// overwrite), and, except after DBARTS_FAILED, the sampler is valid to run on
/// from where its chains stand.
///
/// DBARTS_STOPPED and DBARTS_CALLBACK_FAILED: a draw callback or a sweep hook
/// ended it, by the rule dbarts_draw_callback states.
///
/// DBARTS_INTERRUPTED: under R the run checks for the user's interrupt, and for
/// a time limit, at sweep boundaries, inside a monotone leaf-order count and
/// inside a sweep's Polya-Gamma latent draws, and the interrupt is this
/// status's to report: DBARTS_R_CHECK raises it again. The draws that open the
/// sweep are the augmentation variables of a probit, ordinal, logistic, nbinom,
/// Student-t or aft sampler: a stop inside them leaves no tree of that sweep
/// drawn and each latent this sweep's draw or the previous one (a sampled
/// negative-binomial shape's whole refresh put back). A stop elsewhere - a
/// multinomial sampler's omega or a coupled forest's glue, both drawn inside
/// the tree loop - can leave the sweep partly done. Either is a valid state to
/// run on from.
///
/// DBARTS_NOT_FINITE: a sweep left a chain's fitted values, sigma, fitted
/// variances or the statistic k is drawn from not finite, or drew a linear leaf
/// at a k too small for its values to be computed accurately. The message names
/// the chain, the sweep and what was found. Each chain holds what its last
/// sweep drew, with k and the DART weights as that sweep found them.
///
/// DBARTS_OUT_OF_MEMORY: an allocation inside a sweep failed. Each chain's fits
/// are re-summed from its trees, so the sampler runs on from there.
///
/// DBARTS_FAILED: the sampler is valid to read and to destroy.
///
/// WARNINGS. A run that ends in success, DBARTS_STOPPED included, may warn once
/// it is over, with nothing of the library's live. Under R each is an R warning
/// of its own class, and a handler that exits on it - options(warn = 2),
/// tryCatch(warning = ), a calling handler that stops or invokes a restart -
/// turns it into a jump out of this entry; the run's results are complete and
/// the sampler consistent when it happens. "Once per sampler" below is per
/// handle: an R object that re-creates its sampler from a stored state may warn
/// once more.
///
/// dbartsSlowCountWarning: monotone leaf-order counts of the run were slow. At
/// most once per sampler.
///
/// dbartsKDivergenceWarning: a chain's k grew without bound - under a k prior
/// of infinite scale, a sweep whose leaves were all exactly 0, which leaves k
/// no finite draw. It names the chains of the run that first reached it. Once
/// per sampler, and again after a run under a changed k prior.
///
/// dbartsCloseCallWarning: rounding left a Polya-Gamma latent draw of a
/// logistic or negative binomial sampler undecided, a close call, and that
/// latent was drawn again. It gives the sampler's close calls so far.
/// At most once per sampler.
dbarts_status dbarts_sampler_run(dbarts_sampler* sampler, size_t numBurnIn,
                                 size_t numSamples, dbarts_results* results);
/// Draws the splits of every tree of every chain from the tree prior.
/// DBARTS_FAILED where every draw of a tree left an empty leaf, and
/// DBARTS_INTERRUPTED where, under R, the user's interrupt or a time limit
/// stopped it between two trees. After either, and after DBARTS_OUT_OF_MEMORY,
/// the trees already drawn stand, the one being drawn is a single leaf at 0,
/// the rest are as they were, and drawing again, or a run, is valid.
dbarts_status dbarts_sampler_sampleTreesFromPrior(dbarts_sampler* sampler);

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
dbarts_status dbarts_sampler_setDrawCallback(dbarts_sampler* sampler,
                                             dbarts_draw_callback fn,
                                             void* context,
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
/// updateScale, or the R object's setResponse, setWeights or setActiveRows with
/// updateScale = TRUE - is refused, since no one transform fits chains on
/// different offsets; dbarts_sampler_setOffset, which hands every chain one
/// offset, is not.
///
/// DBARTS_UNSUPPORTED, registering and clearing nothing, on a sampler where a
/// chain's offset can never be written, the one whose dbarts_sampler_setOffset
/// answers the same whatever its arguments.
dbarts_status dbarts_sampler_setSweepHook(dbarts_sampler* sampler,
                                          dbarts_sweep_hook fn, void* context);

/// y has numObservations values, which must be finite and lie in the family's
/// support: 0/1 for probit and logistic, an integer category index in [0, K -
/// 1] for ordinal (counted from 0 here, as every category code in this header
/// is; R's $setResponse counts them from 1), a non-negative integer count for
/// nbinom (the time a fit takes can grow with its counts). A non-finite or
/// out-of-support value is an invalid argument, as it is at creation; gaussian
/// and aft (log survival times) constrain nothing beyond finiteness.
/// updateScale re-derives the internal response transform from the new
/// response, as dbarts_sampler_setOffset's argument does (gaussian and nbinom);
/// pass false once burned in so fits stay comparable. true is refused on any
/// multi-forest sampler, at any forest count, whose per-forest leaf
/// calibrations are stated against the transform it was built with; on a
/// heteroscedastic sampler it restates the variance forest on the new transform
/// as well. A probit, logistic or ordinal sampler has no scale to re-derive and
/// takes true. The swap itself is refused outright on a coupling that caches
/// per-forest state across sweeps rather than re-deriving it. COPIED, on the
/// copy-on-set rule above: the caller's y is free on return.
///
/// updateScale reads the rows in the likelihood, those of positive weight
/// that no mask switches off, each counted once.
///
/// DBARTS_UNSUPPORTED where the sampler admits no response swap at all.
/// DBARTS_SCALE_KEPT is a swap that asked for updateScale on a sampler with a
/// row out of the likelihood whose rows in hold fewer than two distinct values
/// of the response less the offset (of the count, for nbinom): there is too
/// little to derive a transform from, so the transform and the count center in
/// force were kept and the swap made as with updateScale false. A constant
/// response with every row in is DBARTS_OK, and takes the window of width 1
/// about its value.
dbarts_status dbarts_sampler_setResponse(dbarts_sampler* sampler,
                                         const double* y, int updateScale);
/// offset has numObservations finite values or is null to remove; a non-finite
/// value is an invalid argument, as it is at setResponse. updateScale
/// re-derives the internal response transform from the offset-adjusted response
/// (gaussian and nbinom); pass false once burned in so fits stay comparable. A
/// multi-forest sampler, at any forest count, refuses true (see setResponse).
/// COPIED, on the copy-on-set rule above: the caller's offset is free on
/// return. The test rows keep their own offset, which
/// dbarts_sampler_setTestOffset changes, unless they were given in R as at() of
/// the training rows with no offset of their own: then each follows its
/// training row's offset, a sweep hook's for its chain included.
///
/// DBARTS_UNSUPPORTED where the sampler carries no offset at all.
/// DBARTS_SCALE_KEPT is as at dbarts_sampler_setResponse.
dbarts_status dbarts_sampler_setOffset(dbarts_sampler* sampler,
                                       const double* offset, int updateScale);
/// The offset of the sampler's test rows: testOffset has numTestObservations
/// values, or is null to remove it. It is added to the test fits a run
/// reports, in dbarts_results and to a draw callback, from the next run on, and
/// moves no draw. The training rows keep their own offset, which
/// dbarts_sampler_setOffset changes, and dbarts_sampler_predict takes one of
/// its own and reads neither. Test rows whose offset followed the training rows'
/// (dbarts_sampler_setOffset) have the one given here from then on, or none.
/// COPIED, on the copy-on-set rule above: the caller's testOffset is free on
/// return.
///
/// A value may be infinite, unlike a training row's, and its row's fits are
/// then that infinity. Minus infinity is the log of 0, so for nbinom it is a
/// row with no exposure: the log mean is minus infinity and the expected count
/// 0. Under probit and logistic it is a probability of 0, and under ordinal the
/// lowest category for certain; plus infinity is a probability of 1, and the
/// highest category.
///
/// DBARTS_UNSUPPORTED on a multinomial sampler, whatever testOffset is: its
/// fits are probabilities, one for each category, and take no single value. A
/// sampler of several forests that add up takes one, for their sum. A NaN is
/// DBARTS_INVALID_ARGUMENT, and so is any value for a sampler with no test rows,
/// where null is DBARTS_OK and does nothing.
dbarts_status dbarts_sampler_setTestOffset(dbarts_sampler* sampler,
                                           const double* testOffset);
/// Holds the residual standard deviation at sigma (original response scale)
/// until the next call or gaussian draw; the Gibbs conditioning hook. Only a
/// sampler that HAS a residual sd to set takes it: gaussian (Student-t
/// included) and aft. The fixed-unit-scale families (probit, logistic, ordinal,
/// nbinom) pin it at 1 by their own definition, and a heteroscedastic sampler's
/// variance forest (dbarts_sampler_info's usesVarianceForest) owns it row by
/// row, so both answer DBARTS_UNSUPPORTED rather than accept a value nothing
/// would read. A sigma that is not finite and positive is
/// DBARTS_INVALID_ARGUMENT.
///
/// Where the model holds sigma fixed, the value set here is the model's, as one
/// $setSigma sets is: the R object's model field shows it, and a copy and a
/// save made after $storeState() or after a read of that field keep it. A
/// sweep hook's setSigma is its chain's alone and reaches none of them.
dbarts_status dbarts_sampler_setSigma(dbarts_sampler* sampler, double sigma);
/// Writes numChains values to out: each chain's residual standard deviation as
/// it stands, on the original response scale, whether last drawn, set or held
/// fixed. It is 1 on the families that fix it (probit, logistic, ordinal,
/// nbinom and multinomial). Under Student-t errors it is the t distribution's
/// scale, as in a run's sigma. DBARTS_UNSUPPORTED, out untouched, on a sampler
/// with a variance forest (usesVarianceForest), whose rows each have their own.
dbarts_status dbarts_sampler_getSigmas(const dbarts_sampler* sampler,
                                       double* out);
/// Copies the augmentation variable (numObservations x numChains) into out.
/// DBARTS_UNSUPPORTED, out untouched, when the family augments nothing - a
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
/// survival time): the code driving the sampler regresses on these directly. A
/// PRECISION, one per observation, for logistic and nbinom (the Polya-Gamma
/// omega) and for a Student-t residual distribution (the scale-mixing lambda):
/// these WEIGHT a working response and are not on the response scale at all.
/// Note the last case - a sampler whose family is gaussian but whose residual
/// distribution is Student-t (usesStudentResidual) DOES report latents, and
/// they are precisions. A row whose weight is a frequency reports the sum of
/// the precisions of the identical observations it stands for, so that its
/// value carries its weight already.
///
/// A logistic, binomial or nbinom row whose Polya-Gamma shape (its weight times
/// its trials, or times y + r) is 100 or more is fitted without an omega. Its
/// value is drawn when it is first read after a sweep, from its conditional at
/// the fit, offset and parameters then in force, and stands until the next
/// sweep; no later draw of the sampler depends on whether it was read. That
/// takes up to about 50 ns times the shape, so 50 ms for a row of a million and
/// a minute for one of a billion. Under R it checks for the user's interrupt as
/// dbarts_sampler_predict does, with what that asks of the R objects the caller
/// holds: DBARTS_INTERRUPTED, and out then holds nothing to read.
///
/// out is written, never read; nothing is retained.
dbarts_status dbarts_sampler_getLatents(const dbarts_sampler* sampler,
                                        double* out);

/// Fits for new data on the original response scale (binary families give
/// the latent scale, nbinom the log mean), from a borrowed source declaring
/// numPredictors columns over the rows to predict. With tree storage out is
/// xTest->numRows x F x numSavedSamples x numChains from the saved trees;
/// without, xTest->numRows x F x numChains from the live trees, F being
/// dbarts_sampler_info's numFittedValuesPerObservation (category probabilities on
/// multinomial). The saved draws come out OLDEST FIRST - the
/// numSavedSamples most recent recorded draws, however many runs recorded
/// them - so the draw axis is chronological and pairs with the run channels
/// that recorded it, and a store the sampler has recorded nothing into is
/// DBARTS_INVALID_ARGUMENT rather than answered from its unwritten slots.
/// When offsetTest is non-null and F is 1, it has xTest->numRows values added to
/// every sample's fits. None may be NaN; an infinite one is taken and makes its
/// row's fits that infinity, with the meaning dbarts_sampler_setTestOffset
/// gives. When F > 1 it is xTest->numRows x F, column-major, all finite, entering
/// before the softmax as R's offset matrix does, and a
/// null one is refused when the sampler carries a train or test category offset
/// set from R, whose rows are not the predicted rows (an all-zero matrix
/// asks for the offset-free surface). A CSC-backed source routes its rows resident, without
/// a dense materialization. DBARTS_UNSUPPORTED, out untouched, on a sampler
/// of several forests that add up, each multiplied by a basis (BCF): xTest does
/// not state the bases at its rows. The predict method of the R object the
/// handle came from takes them.
/// numThreads is a PER-CALL override that does not persist: 0 means the
/// sampler's own count (dbarts_sampler_setNumThreads), and a resolved count
/// below 1 - including a sampler whose own count was set to 0 - is treated as
/// 1. The replay is bitwise identical at every value: the work is partitioned
/// by (chain, draw), each partition owning its output range whole, and nothing
/// is reduced across threads.
///
/// DBARTS_INTERRUPTED: under R a call on the main R thread checks for the user's
/// interrupt, and for a time limit, between two draws of the fits. The check
/// can run R code and allocate, so every R object the caller holds across the
/// call, the one out points into among them, must be protected.
///
/// After any other failure, an interrupt among them, the sampler is unchanged
/// and out holds nothing to read.
dbarts_status dbarts_sampler_predict(dbarts_sampler* sampler,
                                     const dbarts_predictor_source* xTest,
                                     const double* offsetTest,
                                     size_t numThreads, double* out);

/// Turns saved-tree storage on or off; numSamplesToStore sizes the buffer when
/// on, and must then be at least 1. Turn on for recorded iterations to predict
/// from them later. Changing
/// either discards what the store held: its recorded-draw count returns to 0. A
/// capacity too large to allocate is DBARTS_OUT_OF_MEMORY, leaving the store
/// and its draws as they were. The R object's control does not record this
/// setting, but a state the R object stores carries the store, and a
/// re-creation from that state takes its capacity.
dbarts_status dbarts_sampler_setTreeStorage(dbarts_sampler* sampler,
                                            int keepTrees,
                                            size_t numSamplesToStore);
/// Prints forest number forest's trees to R's console: pre-order, one line a
/// node, a split's variable counted from 1 as getTrees' var is (a leaf prints
/// no variable), a live tree's cut number counted from 1 as its place in the
/// variable's cut points, and leaf values on the engine's internal response
/// scale. The indices this function takes are 0-based. Saved trees are read
/// unless useLiveTrees, which ignores sampleIndices; sampleIndices otherwise
/// address RECORDED DRAWS on dbarts_sampler_predict's oldest-first axis, in [0,
/// numSavedSamples), not store slots. A list of no indices names none, so that
/// nothing is printed. A forest, chain, sample or
/// tree number out of range is DBARTS_INVALID_ARGUMENT, with nothing printed.
dbarts_status dbarts_sampler_printTrees(dbarts_sampler* sampler, size_t forest,
                                        const size_t* chainIndices,
                                        size_t numChainIndices,
                                        const size_t* sampleIndices,
                                        size_t numSampleIndices,
                                        const size_t* treeIndices,
                                        size_t numTreeIndices,
                                        int useLiveTrees);

/// The most threads a run uses, at least one whatever is asked for, and never
/// more than one a chain.
dbarts_status dbarts_sampler_setNumThreads(dbarts_sampler* sampler,
                                           size_t numThreads);
/// printEvery counts kept iterations between progress lines and must be at
/// least 1, verbose or not.
dbarts_status dbarts_sampler_setVerbose(dbarts_sampler* sampler, int verbose,
                                        size_t printEvery);

/// Writes DBARTS_SAMPLER_INFO_INIT's values into the structSize bytes at info,
/// for code that cannot expand the macro, as dbarts_sampler_spec_init does for
/// a spec. forestStride is among the zeros, since only the caller knows the
/// size it compiled dbarts_forest_info at: set it before handing an array.
dbarts_status dbarts_sampler_info_init(dbarts_sampler_info* info,
                                       size_t structSize);

/// Writes a sampler's facts to info, and to the array it names if any, as they
/// stand at the call: info's comments say which can change, so read again after
/// a call that changes one. A struct or an element size too small to be read is
/// DBARTS_INVALID_ARGUMENT with nothing written.
///
/// The one entry that answers during the sampler's own run, to the hook and
/// callbacks the run calls, on whichever thread it calls them: it then writes
/// what it would have just before the run. A thread that only watches the run
/// waits until it returns.
dbarts_status dbarts_sampler_getInfo(const dbarts_sampler* sampler,
                                     dbarts_sampler_info* info);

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
