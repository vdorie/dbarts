# host-neutral-engine: a plain-C specification the engine is built from, build-time math and printing, a status from every entry point, and a creation entry in dbarts.h

Status: LANDED 2026-12-23: S1 2026-11-03, S2a and S2b 2026-12-22, S3 2026-12-23 (commits 8f57ab57c to e6207e946);
S4 2026-12-23 ([Landing note](#landing-note)). Planned 2026-11-03 on
main (c3d268c8f), for dec-B85; amended the same day after a blind critique (BUILD AFTER
AMENDMENTS, then BUILD), for the maintainer's rulings on every open call, and rebased onto main at 8fce28568 after forest-door
landed. S1 LANDED on main 2026-11-03 as its own feature (dec-A260). Rebased onto main at 7937d252f and amended 2026-11-05 for
the work landed or planned since ([Amendments of 2026-11-05](#amendments-of-2026-11-05)): S1 as built, coefficient-prior-live
(dec-A261), hurdle-completion (dec-A262), latents-first (dec-B586, dec-B589), frequency-weights as amended and
approximate-draws (dec-B583 to dec-B585). Rebased onto main at f79874ea8 and amended 2026-11-07
([Amendments of 2026-11-07](#amendments-of-2026-11-07)): dec-B615 (the sampler's facts in one struct), the landings since
7937d252f (coefficient-prior-live, hurdle-completion, latents-first, and the fourth review's slices S-D, S-F and S-A, with
docs-10's R share), the fourth review's S-C, S-B and S-G and frequency-weights' S1 to S3 on their branches, and one new open
call. Rebased onto main at 7e7edb526 and amended again 2026-11-07
([Amendments of 2026-11-07, second](#amendments-of-2026-11-07-second)): dec-B639 rules open call 8, the per-forest facts
reported through an array of per-forest structs at a stated element size; the fourth review's S-C (dec-A269), S-G (dec-A267) and S-B
(dec-A270) landed, and the work in flight placed (rchk-findings, frequency-weights' S7 and S8, state-basis-levels for
dec-B647, small-rulings-1107, approximate-draws, the dec-B640 slice). Rebased onto main at 0db6eb9cb and amended
2026-12-13 ([Amendments of 2026-12-13](#amendments-of-2026-12-13)): dec-B902 (every flat entry that takes a sampler
returns a status; during a run only reads of facts fixed for the run succeed), the header as threaded-chains,
level-shift-capi, the compiled fit callback and the index audit left it, the registration guards of dec-A426 and dec-B787
(which change how S2a carries a refusal), dec-B768, dec-B920, dec-B931, and non-finite-sweep-check on its branch. Eight
calls a C caller would see are taken by recommendation with the maintainer away and listed for him
([Open calls](#open-calls)); revised the same day after its seventh blind critique (eleven findings, all taken). Amended
2026-12-17 ([Amendments of 2026-12-17](#amendments-of-2026-12-17)): the 2026-12-13 close-out (dec-A564's marks: calls 52
and 56 ratified, each with a header sentence, the other six kept), approximate-draws as it now builds (Calls made 35 and
the close-call field both ways, Calls made 44 the rule, its close-call warning on the warning routing, the order), and
dec-B942, dec-B949 and dec-B952; revised the same day after its eighth blind critique (eight findings, all taken).
Rulings, quoted where they settle a call: dec-B85
(the staged route), dec-B84 (the header is pure C), dec-B119 (a status from every entry point, the unwind to the entry point staying), dec-A74 (printing chosen at build time, the
run-time print pointers removed), dec-A73 (a plain-C sigma getter rides this header change), dec-B124 (the specification's
predictor part is `dbarts_predictor_source`, its dense channel stated per column), dec-A50 (the engine's R touchpoints), dec-A20
(creation's refusal channel), with dec-B86 (the header ships what a consumer calls), dec-B87 and dec-A33 (copy-on-set), dec-B112
(destroy stays; "A C consumer should have a path to invalidate a C object"), dec-B56 and dec-B57 (the list, the hash, per-symbol
lookup), dec-B60, dec-A139 and dec-B424 (the version pair stays 1/0 before the release, the hash moves), dec-B111 (the
hash-to-minor CI assertion), dec-B160 and dec-B163 (multinomial run and predict through the flat API, its creation a post-release
door), dec-B186 (the C consumer test compiles and runs on CRAN), dec-A36 (consumers check the boundary under sanitizers
themselves), dec-A32 (a returned integer is a value or a capability status), dec-C01 (full symbol names), dec-C04 (the support
library's print pointers), dec-B571, dec-B572, dec-B575, dec-B582, dec-B577, dec-B578, dec-B579 and dec-B581 (this plan's
open calls, all ruled, and the status words; see [Ruled](#ruled)), and the frequency-weights rulings dec-B563 to dec-B570 and
dec-B580 (the reading of a weight is fixed at creation and the header gains its field in this change; real weights where the
draw is exact; probit and ordinal membership as 0/1 weights; a zero weight alike on every family, its predictive draws NA; a
binomial response for logistic), dec-B615 (the header describes a sampler through one struct led by its size, filled by one
call, the one-fact entries removed; "Yes, let's do that."), dec-B639 (each forest reported through the caller's array of
per-forest fact structs at a stated element size; "Let's just do (d) now, and think ahead."), with dec-B601 (sigma NaN on a sampler with a variance forest, and
a fact saying whether it has one) and dec-B600 (a registered callback receives every channel the fit carries), dec-B593
(approximate-draws' setting is a method name and a separate tolerance), dec-B902 (every flat entry that takes a
sampler returns a status, its values by output argument or in the facts struct; during a run reads of facts fixed for
the run succeed and every other entry returns the invalid-argument status and changes nothing; the deferred R error
after the join retired; revising dec-B811 and dec-A508's call 1), dec-B787 (the flat API converts exceptions at one
guard "written so that it returns a status once the neutral engine lands"), dec-B768 (no latent-kind field in the facts
struct at 1.0), dec-B891 (the shared level move, a chain-view operation), dec-B920 (text a user sees is plain, no
internal names) and dec-B931 (counting from 0 in C and C++, from 1 in R and in messages shown in R), dec-A564's marks
of 2026-12-13 (calls 52 and 56 ratified: "(a)", with the header sentence, and "(a) but keep the message simple"; calls
51, 53, 54, 55, 57 and 58 kept), dec-B949 (a linear leaf set by rounding stops the fit with the non-finite check's
error) and dec-B942 (an at() test offset follows every training-offset write, through dbarts.h or a hook included). The runs behind it: reads of the tree at
c3d268c8f, of stan4bart main (27ef163) and treatSens master (268b2db), and of frequency-weights (da210ce2d); the critic's probe of
R 4.6.2's nmath against Rmath (17,304 points, below). No prototype was built here. The 2026-11-05 amendment read main 7937d252f,
coefficient-prior-live at 0c485ed44, hurdle-completion at d27be2cc7, and the plans latents-first (f3a818b2b), frequency-weights
(72914ff71) and approximate-draws (e0c62e566) on their branches, with S1's builder and review reports; it built nothing. The
2026-11-07 amendment read main f79874ea8 against 7937d252f, the branches review4-prior-predictive (59c3e59a5),
review4-sigest-bases (c170d0f9e), frequency-weights (831e0f434) and approximate-draws (94aed03c1), slice S-B's build
prompt with its plans and accepted critique (its branch, review4-draw-channels, not yet made), stan4bart main (8e23a1b) and
treatSens master (268b2db); it built nothing. The second 2026-11-07 amendment read main 7e7edb526 against f79874ea8 (the
records of S-C, S-G and S-B with their Landing notes and dec-A267 to dec-A270), the branches rchk-findings (843470f35),
frequency-weights (ab739157c), state-basis-levels (5b068cceb, its plan), small-rulings-1107 (2e170e9f1) and
approximate-draws (e50e1145a), dec-B628, dec-B632, dec-B639, dec-B640 and dec-B647, stan4bart main (98db852) and treatSens
master (268b2db); it recounted by grep and built nothing. The 2026-12-13 amendment read main 0db6eb9cb against
7e7edb526 (dbarts.h whole, the flat file's entries and its guard in R_interface_exceptions.hpp and R_interface.cpp, the
ledger entries named above, dec-A426, dec-A508, dec-A532, dec-A541, dec-A545, dec-A548, dec-A552 and dec-A558), the
branch nfsc-plan at 924098f7b (its plan, its dbarts.h, C_interface.cpp and exception-header diffs, and
bartcore/sweep_check.hpp), docs/plans/sampler-core-and-family-records.md, stan4bart main (6cdbe50), treatSens master
(cc2b99a) and CRAN's dbarts page (2026-12-13: reverse LinkingTo stan4bart alone); it recounted by grep and built
nothing. The 2026-12-17 amendment read main 26fef62a9 against 0db6eb9cb (dbarts.h's diff, comments only, and
bartcore/sweep_check.hpp), the approximate-draws branches approximate-draws-2 at 93567b11f and approximate-draws-s2 at
dd4736aba (their diffs of inst/include, C_interface.cpp and the bridge against main), that plan on apx-docs at
c98e5874d, the test-mutations plan on tm-plan at 73849533a, and the ledger from dec-B936 to dec-B955 and dec-A561 to
dec-A581; it built nothing.

agent: S1 landed (one opus implementer, one opus review with its mutants and a fix round). The main feature: S2a, S2b and S3
one opus implementer each (effort high), S2b the riskiest; S4 one sonnet implementer per consumer, in that consumer's own
checkout; S5 sonnet. One opus review per engine slice (S2a, S2b, S3) that runs the mutants below, the same reviewer checking
the fix round unless the fixes change engine behavior. Tier "Changes draws" for every engine slice ([Process by risk](README.md#process-by-risk)): nothing is
meant to move a draw, but every creation route and every flat entry is rewritten, and the gates are the draw-changing tier's.
rng: neutral, bit for bit, on the R build: the equivalence trio, the four snapshot files, tests/cpp and the full tinytest suite
do not move against the baselines benchmarks/baselines/MANIFEST names at the branch's base (at 0db6eb9cb the
equivalence baseline re-recorded for gp-leaf-k-zero, dec-A548, and any later records), and no R message changes but at the two inputs of calls 73 and 75. The standalone build is new; its math is bitwise equal to Rmath on the reference host and within a relative
floor elsewhere; see [RNG class](#rng-class).
window: before the 1.0-0 submission (dec-B85: "post merging into main, but before 1.0 since it might change a number of packages
and is an interface change"). Two features. S1 (build-time math and printing) LANDED on main 2026-11-03. The main feature
(S2a, S2b, S3, then S5) takes sampler-core-and-family-records' SC1 to SC3 between S2b and S3 (dec-B1006, dec-A653);
non-finite-sweep-check (dec-A563, its S2 dec-A575) and stan4bart's
logistic-family S0 (50fd38d74, dec-A567) have landed. It does not wait for approximate-draws, whose whole merge comes
before or after it, each order's work stated (Calls made, 35, 44 and 65);
frequency-weights, state-basis-levels, rchk-findings, small-rulings-1107, the dec-B640 slice (multinomial-setdata),
threaded-chains and level-shift-capi have landed since the sixth amendment
([Interaction with the other pending plans, and order](#interaction-with-the-other-pending-plans-and-order)).
It merges twice, S2a and S2b first and the header stage second (dec-A653), the consumer ports (S4) merging right after the
second.
budget: S1 as built ~910 lines written, 6,329 copied unedited from R's math library and 395 of reduced R headers
(frequency weights' choose.c added 158 more, by S1's recipe). The rest ~6,645 lines written: S2a ~520, S2b ~1,830, S3
~4,295; S4 ~140 in stan4bart and ~50 in treatSens. Agent time for what is left, estimated and not measured: S2a ~16.5, S2b
~33.5, S3 ~43, S4 ~8, S5 ~1, rebases onto main ~5: ~107. Plans here run 1.5 to 2 times low, so 160 to 215 (S1's builder
reported about 3 hours against the ~5 planned, the simplest slice). The 2026-12-13 amendment moved S2a down (refusals
thrown to the guards that landed under dec-A426 and dec-B787, no longer values wrapped at each site: about 400 lines and
5.5 hours less) and S3 up (dec-B902's statuses on every sampler entry and the run-time rule, the sweep hook's statuses, the
non-finite sweep's status, the guard moved into the exported symbols, and consumer.c and test-capi.R grown by threaded
chains: about 770 lines and 6 hours more); its revision after the seventh critique moved S2a down half an hour (a recount
table in place of pins that could not fail) and S2b, S3 and S4 up by 0.5, 1.5 and 0.5 (the bare creation refusal, the
jump type, the entry-kind trait, the run's snapshot, the two in-tree consumers, the finalizer's destroy). The sampler-facts struct (dec-B615, with dec-B639's per-forest element) is
about 440 of S3's lines and 5.5 of its hours, and 35 lines and an hour of S4's. The callback statuses and the status words
(dec-B579, dec-B581), now over the draw callback and the sweep hook, are about 360 of S3's lines and 3.5 of its hours.
Counted under dec-B575's middle course, with the forward-compatibility work it asks for
([Forward compatibility with several forests and multinomial](#forward-compatibility-with-several-forests-and-multinomial)):
about 300 lines and 4 hours over the bare middle course, which itself took 400 lines and 10 hours off every one-forest model.

## Summary for the maintainer

You ruled in September that before 1.0-0 the engine stops depending on R below the layer that talks to R, so that a program
other than R, a Python package for instance, can build and run a sampler through the one C header dbarts ships. This plan builds
that as two pieces of work.

The first, the math and the printing, has landed. The engine and its support code call six of R's numerical routines (the
normal distribution's density, probability and quantile; the t distribution's quantile; the chi-squared quantile; and, since
frequency weights, the log of a binomial coefficient) and R's console. Under R they still call exactly those, and every draw
an R user makes was checked to be bit for bit the same. Any other build uses a copy of R's own routines, kept in the
repository but left out of the package R users install, and writes to standard output.

The second is the rest. Today the code that turns R's control, model and data objects into an engine reads those objects
directly. It will instead fill one plain C description of the sampler - its data, family, priors, how its weights are read, a
binomial response's trial counts, and run settings, each already resolved - and the engine is built from that description
alone. R still does everything R does now. Nothing an R user sees changes. Then the header changes once, so stan4bart and
treatSens rebuild once: a program can create a sampler from that description, every entry that takes a sampler returns a
status in place of raising an R error, the failure's message can be read back, each chain's current sigma can be read, the
predictor description says column by column which block a column's values sit in, and a sampler's facts are read in one call
into one struct, in place of the eleven separate calls that report them today. stan4bart and treatSens then check those
statuses, and stan4bart reads its sizes from the struct; an R user of either sees the same errors, interrupts and time limits
as today.

Since the last amendment, in November, three things changed what this plan builds. On 2026-12-10 you ruled that every entry
taking a sampler returns a status, and that during a run only reads of facts fixed for the run succeed; the plan had kept the
entries that cannot fail returning their value, and threaded chains had made a misused entry raise an R error after the run.
Threaded chains also put a per-sweep hook and a small per-chain view in the header, and the level move added one operation
to that view; the plan now gives the hook the same statuses as the draw callback. And two fixes of last month mean no C++
exception can reach R's own code from any entry, which lets this plan report a refusal by throwing it to those guards rather
than by returning a value at about a hundred places: the same messages, about 400 fewer lines.

Eight choices a C programmer would see were made by recommendation while you were away. On 2026-12-13 you were shown
two and kept both, each with a sentence for the header: the facts call works during a run, answering with the facts as
the run began, and the header says the saved-draw count then leaves out the run's own draws; and run-end messages count
chains and sweeps from 1 while indices count from 0, said in one short sentence. The other six were kept without coming
to you, since neither review flagged them: a status of its own for a sweep that leaves values not finite; the hook and the
callback sharing the stopped and failed statuses; the chain view's operations typed as statuses; the guard placed in the
entry itself; destroy returning a status; and the hook's R-error case closed in the same slice.

You ruled one more call on 2026-12-17 (dec-B959): since 2026-12-15 the not-finite stop also covers a linear leaf at a
k too small to compute, so that status keeps its name and its fixed words are "a sweep left values that are not finite
or not accurate". One question belongs to the approximate draws: whether the header reports their close calls; ruled
before this work writes the header, the field lands with it; ruled later, it is an addition no package has to rebuild
for.

What is left costs about 6,600 lines and roughly 160 to 215 agent-hours. Between S2b and
S3: the sampler-core rework (dec-B1006). Before it all, the non-finite sweep check and the small dbarts part of
stan4bart's logistic family work have landed. The approximate draws may merge before or after it; either way works. The
header and its token change once, at this plan's second merge, and stan4bart and treatSens ports merge right after. A stan4bart
binary built before stops at its first fit with an error naming a removed call. A treatSens binary built before still
runs, but it no longer hears about an interrupt or a failed run, and could read a failed run's empty results as draws.
So both are rebuilt from source.

## Goal

The engine, the support libraries and the flat C entry file compile and run with no R header and no R library: a tests/cpp
recipe builds them into a plain C consumer that creates, runs, predicts, reads sigma and the sampler's facts and refuses through
statuses alone, and no R symbol is in its binary. Under R every draw, every message (but at the two inputs of Calls made, 73 and 75) and every printed line is what main produces at the base of each
branch. Every creation route, R's and the new flat one, fills one plain-C specification and passes one translate-and-validate
stage. Every flat entry that can fail returns a `dbarts_status`, its message readable on the calling thread. stan4bart and
treatSens build against the new header and pass their suites.

## Context

- The rulings above, read whole in docs/decisions.md; TODO's "host-neutral engine" item, whose list of touchpoints this plan
  completes (below) and whose "Rewords the Python-binding entry" S5 carries out.
- The engine's creation inputs are already plain C++ structs with borrowed pointers: [`SamplerOptions`](../../src/bartcore/chain.hpp),
  [`AmplitudeSpec`](../../src/bartcore/combiner.hpp), [`ForestSpec`](../../src/bartcore/combiner.hpp),
  [`MultinomialSpec`](../../src/bartcore/combiner.hpp), [`PredictorSource`](../../src/bartcore/data.hpp), consumed by the
  factories [`createSampler`](../../src/bartcore/factory.hpp), [`createSamplerOverStore`](../../src/bartcore/factory.hpp),
  [`createAmplitudeSampler`](../../src/bartcore/factory.hpp) and [`createMultinomialSampler`](../../src/bartcore/factory.hpp). What
  is R-shaped is the stage above them.
- The R parse: [`parseSamplerSpecification`](../../src/R_interface_bartcore.cpp) fills three bridge structs from the S4
  objects, `optionsFromParsed` (since S2b the build stage's [`fillOptions`](../../src/sampler_build.cpp)) turns them into options (reading the DART prior off the model
  object directly), and [`createHolder`](../../src/R_interface_bartcore.cpp) adds the survival status, the variance record, the
  forest records and bases, the move record, the chain generators ([`makeGenerators`](../../src/sampler_build.cpp)), the
  factory call through [`createSamplerOrRaise`](../../src/R_interface_bartcore.cpp), the test predictors and the verbose summary
  ([`printInitialSummary`](../../src/R_interface_bartcore.cpp)). Two more routes build engines,
  [`createMultinomialCountsHolder`](../../src/R_interface_bartcore.cpp) and
  [`createMultinomialDataHolder`](../../src/R_interface_bartcore.cpp); [`bartcore_createDataHandle`](../../src/R_interface_bartcore.cpp)
  builds a `ColumnStore`, not an engine, and [`bartcore_createFromHandle`](../../src/R_interface_bartcore.cpp) builds xbart's
  fold engines over it.
- The flat entries: [`translateSource`](../../src/C_interface.cpp) validates a caller's predictor source (on R's transient
  stack); every refusal is an `Rf_error`; since dec-B787 every flat entry is registered through
  `GuardedApiEntry` (retired: [`GuardedApiEntry`](../../src/R_interface_exceptions.hpp)), which refuses a call made during its sampler's own run
  (`refuseDuringRun`, an INVALID_ARGUMENT for the six entries `returnsStatus` marks, a recorded misuse the run raises after
  the join for the rest, dec-A508) and runs the body under `callRaisingExceptions` labeled with the entry's name, "written
  so that it returns a status once the neutral engine lands"; a run's callback raise travels as an
  `UnwindJump` (retired: [`UnwindJump`](../../src/R_interface_exceptions.hpp)) the entry resumes; the poll
  [`userInterrupted`](../../src/R_interface_bartcore.cpp) consumes either an interrupt or an R error raised while polling (a
  `setTimeLimit` expiry, pinned in test-monotone.R), and [`raiseInterrupt`](../../src/R_interface_bartcore.cpp) re-raises the
  one it consumed, at five sites on main: the flat run, the R run, its burn-in route, the sweep-closure entry and S-C's
  [`bartcore_sampleHyperparametersFromPrior`](../../src/R_interface_bartcore.cpp), which polls once after a call that made
  joint draws; a slow monotone count warns through `raiseSlowCountWarning` (retired: [`raiseSlowCountWarning`](../../src/C_interface.cpp)). The handle is the
  bridge's holder, [`dbarts_sampler_t`](../../src/bridge_core.hpp), which carries no R type.
- R frames and C++ exceptions: since dec-A426 (2026-11-10) every .Call entry is registered as
  [`GuardedEntry`](../../src/R_interface_exceptions.hpp) and [`unwindProtect`](../../src/R_interface_bartcore.cpp) runs its
  body under the same `callRaisingExceptions` inside `R_UnwindProtect`, so an exception thrown anywhere under an R entry or
  a flat entry becomes an R error with its `what()` at that boundary, after its unwind has run; the sites that act between
  a failure and its raise (`PutRNGstate`, releasing a part-way sampler, the context messages of setControl, setState and
  installForests) catch first (dec-A426, call 4). This plan's sixth amendment predates it. The shared refusals declared in
  R_interface_bartcore_common.hpp, seventeen on main (`validateResponseSupport`, `enforceBinaryWeightPolicy`, `refuseNonFinite`,
  thirteen more validators, and the `[[noreturn]]` `refuseCountOverCap` the first two call), raise `Rf_error` today; their names
  stand on 74 lines of R_interface_bartcore.cpp, definitions included, and 12 of the flat file, at main 7937d252f and at
  f79874ea8 alike (the first count, "about 60" at c3d268c8f, missed some; comment lines are not counted). frequency-weights'
  S2 and S3, on its branch at 831e0f434, add three (`refuseWeightedCountsOverCap`, `refuseWeightedTrialsOverCap`,
  `refuseBinomialResponseSwap`), twenty in all on 90 bridge lines and 13 flat. The bridge's other `Rf_error` sites are R's own
  and stay: 421 lines of the file at f79874ea8, 379 at c3d268c8f, forest-door adding 32, coefficient-prior-live 5 and the
  fourth review's S-D and S-A 5; 428 on frequency-weights' tip and 423 on S-C's. At main 7e7edb526 (the second 2026-11-07
  amendment, a grep of the twenty names in the two files with comment lines dropped, a wider match than the counts above,
  which matched calls and definitions only): S-C, S-G and S-B moved no shared-refusal line (90 bridge and 20 flat lines at
  f79874ea8 and at 7e7edb526 alike, 108 and 21 on frequency-weights' tip ab739157c), and added three R-only `Rf_error` lines,
  S-C's two (a captured engine refusal and the attempt count) and S-B's setCutPoints refusal, about 424 by the earlier count;
  frequency-weights' tip adds eight over its base. S2a recounts on the base it starts from, by one rule.
- Process-wide state on the predict path: [`predictPartition`](../../src/bartcore/sampler.hpp), a plain struct holding a
  `std::vector`, is written by every predict and read by a test hook; it is safe today only because predict is main-thread-only.
  [`testFitPartition`](../../src/bartcore/chain.hpp) is relaxed atomics, last writer wins, a diagnostic no answer reads.
- Engine exception types: `std::invalid_argument` (thirteen sites at main, forest-door's one and S-C's two, the
  hyperparameter draw's refusals, included; S-B added none), `std::length_error` (two, saved-tree storage past the addressable size),
  `std::bad_alloc` (one), `std::logic_error` (one, S-A's: [`Sampler::run`](../../src/bartcore/sampler.hpp) started while a
  run of the same sampler is in progress, as from inside its sweep hook or a draw callback), and `std::runtime_error` at
  three: the two prior-draw exhaustions in [`Chain::sampleTreesFromPrior`](../../src/bartcore/chain.hpp) and predict's join, which rethrows any worker
  failure, an allocation failure included, as `runtime_error("predict worker w failed: ...")`. Since S-A an allocation
  failure inside a sweep, a prior tree draw or a rebuild leaves each chain as its state describes, its fits re-summed from its
  trees, a valid state to run on from (dec-A266; residuals in TODO allocation-failure-residuals).
- The R touchpoints below the bridge, as S1 left them on main (dec-A260):
  - math: the engine and the support library call six names spelled with every flag, `ext_pnorm`, `ext_qnorm`, `ext_dnorm`,
    `ext_qt`, `ext_qchisq` and `ext_lchoose` ([nmath.h](../../src/include/external/nmath.h); `ext_lchoose` added by frequency
    weights, `ext_dt` gone since the Student-t log-likelihood takes the engine's own density, 8d873c08c), R's own routines in the R package and a
    renamed copy of R 4.6.2's nmath under `DBARTS_HOST_STANDALONE` (standalone/nmath, build-ignored). The qt serves
    [`forestMapEntry`](../../src/bartcore/combiner.hpp) (a coefficient's t prior, at creation and at a live restatement,
    coefficient-prior-live's `Chain::setForestCoefficientPrior` among them, on its branch) and the qchisq
    [`ChiKHyperprior::medianOfChi`](../../src/bartcore/model.hpp); qnorm is on the hot path through
    [`ext_rng_simulateStandardNormal`](../../src/external/randomNorm.c), pnorm and qnorm in the truncated normal draws
    ([`ext_rng_simulateTruncatedNormalScale1`](../../src/external/random.c)).
  - printing: [`ext_printf`](../../src/include/external/io.h) and `ext_fflush_stdout` are R's console in the R package and
    standard output standalone, where standalone/io_standalone.c gives the message, warning and error routines; misc's print
    pointers and their five installers are gone.
  - R's own generators, `.Random.seed` and `set.seed` in src/external/randomBase.c compile in the R package only.
  - in the bridge's own core, still: `R_alloc`, `R_finite`, `R_UnwindProtect` (the callback leaf,
    [`ShippedDrawHook`](../../src/bridge_core.hpp)), `R_CheckUserInterrupt` (the poll).
  - The residual prior's chi-squared quantile is already the bridge's (`sigmaRawScale`), as dec-B85 has it.
- Build: src/Makevars.in sets no `OBJECTS`, so every .c and .cpp at the top of src/ is compiled into dbarts.so. configure (which
  reads `R CMD config`) generates src/config.hpp, src/misc/config.h, src/external/config.h and src/include/misc/types.h from
  their `.in` files; Windows uses checked-in `.win` variants, and a standalone build the checked-in standalone/config (S1).
  R's compiler on the reference host is `clang -arch arm64` with `-falign-functions=64 -Wall -g -O2`, so contraction of
  a * b + c is clang's default, on.
- tests/cpp (S1): the default target links libR and holds the nmath suite (the copy against libR on a 36,093-point grid);
  `standalone-math` builds misc (through misc's own Makefile), external and the copy with the switch into build-standalone and
  checks the binary references nothing of R; `r-math-symbols` checks dbarts.so calls R's six routines and carries no copy;
  `standalone-config` compares the checked-in configuration headers' macro values with configure's. No target yet compiles the
  engine, the bridge's core or the flat entry file without R: that is S3's `standalone-consumer`.
- The shipped header: [`DBARTS_C_API_LIST`](../../inst/include/dbarts/dbarts.h), [`DBARTS_C_API_HASH`](../../inst/include/dbarts/dbarts.h)
  checked against [`dbarts_apiToken`](../../src/C_interface.cpp), [`dbarts_predictor_source`](../../inst/include/dbarts/dbarts.h)
  (today a dense column's index is read in the block its STORE kind selects, the rule dec-B124 replaces),
  `DBARTS_SWAP_STATUS_LIST` (retired: [`DBARTS_SWAP_STATUS_LIST`](../../inst/include/dbarts/dbarts.h)). The shipped test consumer
  [`capi_hash`](../../inst/tinytest/capi/consumer.c) and its handshake arms.
- Consumers, read-only, at stan4bart main 6cdbe50 and treatSens master cc2b99a (2026-12-13), all in src/init.cpp for
  stan4bart: run (2 sites), sampleTreesFromPrior, setOffset, setSigma, setTreeStorage (2), setVerbose, setDrawCallback (with
  a channel mask), setSweepHook (tested `== 0`), predict, printTrees, destroy, the version pair, and seven one-fact
  entries at twelve sites (numChains 3, numPredictors 3, numSavedSamples 2, numObservations, numTestObservations,
  kIsSampled, and numTrees of forest 0 bounding printTrees' indices); from its sweep hook, on dbarts' workers, the chain
  view's setOffset and setSigma (each tested `< 0`) and drawSharedLevelShift (a switch on OK, UNSUPPORTED and
  INVALID_ARGUMENT, any other value thrown); its draw callback reads `dbarts_draw`, and its compiled callback is a
  `dbarts_fit_callback`. getLatents is no longer called (the latents channel replaced it). treatSens calls run (4),
  setResponse (4), setOffset, setSigma, setVerbose (2), setNumThreads (2), destroy (2) and the version pair, in
  src/R_interface.cpp, src/bartTreatmentModel.cpp and src/sensitivityAnalysis.cpp, ignoring every return. Both define
  `DBARTS_USE_STUBS`; neither defines `DBARTS_REQUIRE_EXACT_ABI`; neither creates through C. CRAN lists stan4bart alone as
  linking to dbarts (2026-12-13); bartCause, bairrtt and the ten reverse imports link nothing of dbarts.
- docs/plans/pure-c-header.md (the last header change, its slices and gates), docs/design/consumer-spec-surface.md (why one
  resolution home), docs/design/r-c-division.md, error-style.md (R7, a flat entry names itself; R8, the R message is canonical
  and a C backstop is worded apart), docs/design/frequency-weights.md on its branch, [Callbacks and errors](../architecture.md#callbacks-and-errors),
  [Reproducibility contract](../architecture.md#reproducibility-contract), docs/plans/python-bindings.md.
- The work landed since the fourth amendment: docs/plans/coefficient-prior-live.md, docs/plans/hurdle-completion.md and
  docs/plans/latents-first.md (Landing notes), the fourth review's records in docs/plans/review-2026-11-06/ (r-surface.md,
  r-surface-2.md, engine-robustness.md, docs.md), and since the fifth its prior-predictive.md (S-C, dec-A269),
  sigest-bases.md (S-G, dec-A267) and draw-channels.md (S-B, dec-A270), each with its Landing note. The work that lands
  around this plan, each on its branch until merged: TODO rchk-findings (branch rchk-findings);
  docs/plans/frequency-weights.md (Interaction with the other pending plans, and order); docs/plans/state-basis-levels.md
  (dec-B647); TODO multinomial-setdata (dec-B640, no plan yet); docs/plans/approximate-draws.md (What is built, Decision);
  TODO capi-sampler-info (dec-B615, dec-B639); S1's builder and review reports in scratch/hnm-s1 and scratch/hnm-rev.
- The header as main 0db6eb9cb leaves it (1,460 lines; token 0x8a9c14b4c33496fb; version pair 1/0), against 7e7edb526:
  - `DBARTS_STATUS_LIST` and `dbarts_status` already exist, three-argument with words, holding OK 0, UNSUPPORTED -1 and
    INVALID_ARGUMENT -2 (threaded-chains, for the chain view and the run-time refusal), the values and words this plan's
    table gives them; `DBARTS_SWAP_STATUS_LIST` (NONE 0, DONE 1, SCALE_KEPT 2) still stands beside it.
  - The sweep hook (`dbarts_sweep_hook`, `dbarts_sampler_setSweepHook`, a capability int 1 or 0) and the chain view
    (`dbarts_chain_view`, `DBARTS_CHAIN_VIEW_OPS`: setOffset, setSigma and level-shift-capi's drawSharedLevelShift, each
    returning an int holding a `dbarts_status`, called on workers, R-free), from threaded-chains (dec-A453, dec-A508) and
    level-shift-capi (dec-A532, dec-B891). A hook's nonzero return stops the run by the draw callback's sign rule and the
    run returns normally.
  - `dbarts_sampler_setDrawCallback` gained a channel mask (`dbarts_draw_channel`, `DBARTS_DRAW_ALL` naming exactly the
    listed channels), and `dbarts_draw` a `latents` channel.
  - DURING A RUN: every flat entry on a sampler during its own run is refused at the registration guard; a status entry
    returns INVALID_ARGUMENT, a value entry answers 0 and a void one does nothing, and the run raises an R error naming the
    first such entry after the join (dec-B811, dec-A508). dec-B902 retires that raise.
  - The compiled fit callback, an R surface: `dbarts_draw_result`, the C++-only `dbarts_fit_callback` and the
    R-only inline `dbarts_makeFitCallbackPointer` (guarded by `R_INTERNALS_H_`), with `DBARTS_FIT_CALLBACK_TAG` (dec-A545,
    dec-A552). Its RETURN reserves positive values. It is called through R's run, not `dbarts_sampler_run`.
  - setResponse takes an ordinal response counted from 0, printTrees prints a split variable and a cut number from 1
    (the index audit under dec-B931, dec-A552).
  - The token folds six enums, the statuses' words, `DBARTS_DRAW_ALL`'s value, three callback types' text, the view
    operations' text and five structs (results, predictor source, draw, chain view, draw result).
  - non-finite-sweep-check, on branch nfsc-plan at 924098f7b and landing before this plan's build, adds two comment
    paragraphs to `dbarts_sampler_run` (no token move): a sweep that leaves values not finite raises R's
    `dbartsNonFiniteSweepError` after the join, with no call and without the `dbarts_sampler_run: ` prefix (its call B,
    under dec-B920), and a k that grew without bound raises R's `dbartsKDivergenceWarning` after the run. The engine
    throws `bartcore::NonFiniteSweep` (a `std::runtime_error` carrying chain, sweep, grow and quantity, its `what()` the
    sentence a user reads, counting chains from 1); `CapturedError` gains the fields and the flat run evaluates R's
    `stopNonFiniteSweep` and `warnOnKDivergence`.
  - multinomial-setdata (dec-A541), k-infinite-draw (dec-A558) and gp-leaf-k-zero (dec-A548) moved bridge and engine
    code (the holder's counts on setData, the state's k checks, the gp draw) and no header line.

## Constraints

- Neutral on the R build: no draw, message, warning or printed line changes; the gates in [Tests and gates](#tests-and-gates).
  One exception, ruled: the R error a run raised after C code called a refused entry during it is retired (dec-B902); only
  compiled code that misuses the header reaches it, and that code now reads INVALID_ARGUMENT.
- No C++ exception crosses an R frame or leaves an `unwindProtect` body; no R jump crosses a C++ frame that owns anything.
- The header stays pure C (dec-B84): `gcc -std=c99 -pedantic` and `g++ -std=c++11` on its prototype view with no R include
  path (the tests/cpp header-compiles target). The version pair stays 1/0 and the hash is re-baked (dec-B60, dec-B424).
- No run-time hook for math, printing or interrupts (dec-B85, dec-A74): each is chosen when the code is compiled.
- Nothing only a standalone build compiles sits where the R package build compiles it or ships in the source tarball.
- The R surface is untouched: no R function, argument, return shape or help text changes, except the help's C section
  (dbarts-embedding.Rd).
- Out of scope: a C creation path for multi-forest or multinomial models (dec-B575 and dec-B160: a later append, whose
  shape this plan fixes); an opaque C state buffer (dec-B84, conditional on a consumer); a shipped standalone library or build
  system beyond the tests/cpp recipe; any R wrapper for a C-created handle; the SamplerShape fields that size the bridge's arrays
  (dec-A50 names them; no ruling asks this arc to move them); frequency weights' and the binomial response's own work (below);
  compatibility for development consumer binaries built against today's header (below).

## What stays with R

The R parse keeps every step that needs R or that R alone resolves, and hands the specification values, never R objects:

- ingestion: the formula and matrix interfaces, `dbartsData`, factors and their levels, sparse and mixed containers, `Surv`,
  the hazard expansion, `cbind(successes, failures)` once dec-B567 lands, `na.action`;
- resolution ([`resolveSamplerSpec`](../../R/spec.R)): the family from the response shape (the spec takes a stated family,
  never `DBARTS_FAMILY_AUTO`), ordinal recoding, the weight policy and `weights.type = NULL`'s reading (dec-B564: the spec takes
  the resolved reading), the starting sigma estimate, offset normalization, the prior vocabulary and its evaluation, the
  per-family defaults;
- the residual prior's chi-squared quantile (dec-B85): the spec carries the resulting scale;
- seeds drawn from R's stream when the control states none: R hands the chain seeds (see [Seeding](#seeding));
- every refusal that names an R thing - a column or forest by its R name, a slot, `$setData`, `dbartsSpec()` - stays raised in
  the R parse before the spec is filled, worded as now; the shared stage repeats the predicate in its own words (R8);
- the verbose creation summary, which prints the residual prior's quantile the spec does not carry;
- the records a re-created sampler reads (cut grids and their mass, the columns seen missing, a leaf standardization, the
  calibration map's anchor and unit, a numeric basis column's scale), the multi-forest records, multinomial counts and the data
  handle's prebuilt store: these ride the internal extension (below), which only the R bridge fills.

## Design

### The specification

Two plain-C structs, one shipped and one internal:

- `dbarts_sampler_spec`, in dbarts.h (from S3; src/spec_internal.h until then): a caller-filled, `structSize`-led struct
  (the `dbarts_predictor_source` contract in the caller-to-library direction) holding the middle of the model dec-B575
  names, every value resolved: 52 fields after `structSize` with frequency weights' `trials`, 51 without it (the
  ruling's "about 45" was an estimate). Its fields, grouped (the order below is the struct's):
  - data: `x` (a `dbarts_predictor_source`, its typing channel READ at creation, which gives `columnTypes` and `categoryCounts`
    the reader dec-B124 owes them), `y`, `trials` (frequency weights' binomial response, read under LOGISTIC only: a per-row
    trial count with `y` the successes, NULL a 0/1 response; a non-NULL `trials` under any other family is refused),
    `weights`, `weightsType` (a `dbarts_weights_type`, below, read only when `weights` is non-NULL), `offset`,
    `survivalStatus` (aft, double 0/1 per row as R holds it), `xTest` (a second source, 0 rows for none), `testOffset`, `numCuts` and
    `maxNumCuts` (one or per column), `useQuantiles`;
  - family: `family` (a `dbarts_family`, 1 to 7), `sigmaEstimate`, `sigmaIsFixed`, `sigmaPriorDf`, `sigmaPriorScale` (R's
    `qchisq(1 - q, df) / df`), `residualDf` (read under STUDENT: positive fixes it, 0 estimates it), `numCategories` (ordinal
    K), `shape` (nbinom: positive fixes r, non-positive estimates it);
  - leaf prior: `k`, `nodeScale`, `namedSd` (NaN none), `kIsDrawn`, `kPriorDf`, `kPriorScale`;
  - tree prior: `numTrees`, `base`, `power`, `splitProbabilities`, `useDart` and DART's six (`dartA`, `dartB`, `dartRho`,
    `dartAlpha`, `dartUpdateAlpha`, `dartUpdateDelay`);
  - run: `numChains`, `numThreads`, `numThin`, `keepTrees`, `numSamplesToStore`, `verbose`, `printEvery`,
    `singlePrecisionResidual`, `hasSeed`, `seed`, `chainSeeds`;
  - engine limits: `categoricalExhaustiveCap`, `testFitParallelCutoff`, `predictParallelCutoff`, `sparseDensityThreshold`.

  Appended in a later minor when a binding asks (dec-B575), each group taking effect only when its fields are non-zero: the leaf
  models (`leafModel`, giving `dbarts_leaf_model` its first reader, leaf covariates, the GP settings), monotone fits, the
  constraints (columns, interactions, blocks), the move settings, approximate-draws' latent sampler setting (zero the default
  rule, as R's NULL; see Calls made, 35) and the variance forest; then several forests and multinomial
  ([Forward compatibility with several forests and multinomial](#forward-compatibility-with-several-forests-and-multinomial)). Until then the R parse hands these to the build stage
  through the internal extension, in the layout the append will ship.

  `DBARTS_SAMPLER_SPEC_INIT` and `dbarts_sampler_spec_init()` (dec-B582) set `structSize` and `dbarts()`'s defaults for a
  gaussian response wherever they are numbers, NULL for every vector, `weightsType` PRECISION, and no seed (`hasSeed` 0). The
  header lists the values R resolves per family (probit's node scale, for one), since the spec carries no "the family's default"
  marker: one resolution home, as dbartsSpec()'s design argued.
- The weights' reading: `DBARTS_WEIGHTS_TYPE_LIST`, PRECISION 1 and FREQUENCY 2, a field of the family part as dec-B564 has it
  ("the shipped header gains one field in dec-B85's change"). The spec holds the resolved reading, never "the family's own": R
  resolves `weights.type = NULL` before filling it. With `weights` NULL the field is not read, so the initializer's PRECISION
  refuses no spec without weights (a logistic one, for instance). With weights, the build checks the pair against dec-B563,
  dec-B564 and dec-B568 to dec-B570 (FREQUENCY on the gaussian-type families at real weights and the Polya-Gamma families at
  whole numbers; PRECISION only where there is a residual scale; 0/1 weights under either, membership on probit and ordinal;
  a 0 a row out of the likelihood on every family, logistic included) with the words frequency weights gives R, prefixed:
  the rows of that plan's resolution table, as built, which a later engine change widens by the build taking what the engine
  then takes (approximate-draws' S3, real weights on logistic and the binomial under its route, among them), never by a new
  field. With frequency weights landed first, as recommended, S2b translates that table as it stands; were this plan first,
  FREQUENCY would be taken only where it reads as the family's own (the Polya-Gamma families' counts, 0/1 weights) until
  frequency weights widens it. The spec says nothing of predictive draws: a 0 row is still drawn, so the stream is what it
  was, and its draws are set to NA where dec-B580 puts it, on every family, its fitted value still reported.
- `bartcore_bridge::SpecExtension`, internal (src/spec_internal.h, plain C structs and arrays), in two parts. The PUBLIC-SHAPED
  part holds what later appends will ship, already in their sketched layout: the one-forest groups 1.0 leaves out (leaf models,
  monotone, constraints, moves, approximate-draws' latent sampler setting once that is built, variance forest), the
  several-forest records (`ForestRecord`, field for field the sketched
  `dbarts_forest_spec`) and the multinomial record (`MultinomialRecord`, the sketched multinomial fields). The R-ONLY part holds
  what no C caller will state: the re-creation records (cut grids and mass, columns seen missing, a leaf standardization, the
  calibration map's anchor and unit, a numeric basis column's scale as first computed, a sharer's share as first set), the data
  handle's prebuilt store, the creation mask and the unit count (`tooFewUnitsIn`). Empty, it is the flat entry's.

One stage, `buildSampler(const dbarts_sampler_spec&, const SpecExtension&)`, in a new R-free src/sampler_build.cpp: validates
the spec with neutral words (the 1.0 reading rules of
[Forward compatibility with several forests and multinomial](#forward-compatibility-with-several-forests-and-multinomial)
included), translates both sources through the one `translateSource` (dec-B124: the flat predict entry,
creation from C, and the R parse's views all pass it), fills the engine structs, makes the chain generators from the seeds,
selects and calls the factory, installs the move record, the test predictors and the test offset, and returns a holder or a
refusal. The engine creation routes (createHolder, the two multinomial holders, createFromHandle over the handle's store) and
`dbarts_sampler_create` call it; createDataHandle fills the spec's predictor part, passes `translateSource` and builds its store
from the result. What createHolder does today in that order moves there whole; only the SEXP reads stay behind.

### Forward compatibility with several forests and multinomial

dec-B575 asks the 1.0 shape to be ready for creating several-forest and multinomial models from C, so that adding them later is
an append under dec-B86's minor bump and no 1.0 field changes meaning. The later append, sketched (not shipped at 1.0):

```c
/* appended to dbarts_sampler_spec, after every 1.0 field and every one-forest group appended before it */
size_t numForests;                    /* 0: the one forest the 1.0 tree and leaf fields describe */
size_t forestStride;                  /* sizeof(dbarts_forest_spec) as the caller compiled it */
const dbarts_forest_spec* forests;    /* numForests elements, forestStride bytes apart */
const int* counts;                    /* MULTINOMIAL: n x K counts, category-major; y unread */
const int* trials;                    /* MULTINOMIAL: per-row trial count n_i */
const double* categoryOffset;         /* MULTINOMIAL: n x K offset, category-major; offset unread */

typedef struct {                      /* one forest of a several-forest sampler */
  size_t numTrees; double base, power;                    /* tree prior */
  double sd, sdMultiple; int updateAmplitude; double amplitudeDf;   /* size: the forest statement */
  const size_t* columns; size_t numColumns;               /* columns it may split on, NULL all */
  int kind;                           /* dbarts_forest_kind: NONE 0, LEVELS 1, NUMERIC 2 */
  const double* basis; size_t numBasisColumns;            /* the forest's coefficient basis */
  /* then, as the one-forest groups append them: interactions, blocks, moves, per forest */
} dbarts_forest_spec;
```

The element is the engine's [`ForestSpec`](../../src/bartcore/combiner.hpp) (a `ForestStatement`, a `ForestStructureSpec`, a
kind and a basis) in C. It carries no share: forest-door, landed, keeps `ForestSpec::share` as a sharer's part of its group's
prior variance "as a first creation set it", which "No caller states"; the build derives the group (`forestSharers`: the forests
with no basis that state no sd and no df), and the share rides the extension's R-only part as a re-creation record. The
multinomial part is the engine's
[`MultinomialSpec`](../../src/bartcore/combiner.hpp): K is the 1.0 field `numCategories`, the shared category forest is the 1.0
tree and leaf fields (`numTrees`, `base`, `power`, `k`, `nodeScale`), and counts, trials and the category offset are the three
appended pointers. The result side is already there: the flat run sizes `dbarts_results` by F
(`numFittedValuesPerObservation`, K or the forest count) and V (`numVariableCountForests`), both facts-struct fields from S3,
and multinomial runs and predicts through the flat API today (dec-B163), so the append adds nothing to `dbarts_results`. The
reported side is there from 1.0 too: the facts struct reports each forest through a caller's array of `dbarts_forest_info`
at a caller-stated stride (dec-B639; [The sampler's facts (dec-B615)](#the-samplers-facts-dec-b615)), forest f of it the
forest f of `forests` above, of `dbarts_draw` and of printTrees' index.

Invariants every 1.0 description keeps, under the append and any later one:

1. Zero means absent. Every appended field's all-zero bytes (0, NULL) mean "not used": the build behaves as the build before the
   append did. `DBARTS_SAMPLER_SPEC_INIT` and `dbarts_sampler_spec_init` zero everything they do not set.
2. A 1.0-sized description to a later build: the build reads `structSize` bytes and treats every field past them as zero, so a
   1.0 description is one forest (`numForests` 0) of a 1.0 family, read exactly as at 1.0. This is the existing `structSize`
   contract of `dbarts_results` and `dbarts_predictor_source`, in the caller-to-library direction.
3. A later-sized description to an earlier build: the build accepts it only if every byte past the `structSize` it knows is
   zero, and otherwise returns UNSUPPORTED naming the first unknown nonzero byte's offset, the rule Linux's extensible structs
   (`openat2`, `clone3`) follow. A newer caller using only 1.0 features runs on a 1.0 library; one asking for several forests
   is refused, never silently given one.
4. The 1.0 tree prior fields (`numTrees`, `base`, `power`) describe THE forest when there is one: the single forest, or under
   MULTINOMIAL the forest every category forest copies, as `MultinomialSpec` shares one `MultinomialForestSpec`. With
   `numForests` > 0 they are not read; every forest states its trees in its element, and nothing is inherited from them. The
   1.0 leaf prior fields (`k`, `nodeScale`, `namedSd`, `kIsDrawn`, `kPriorDf`, `kPriorScale`) keep one meaning under every
   structure: the model's leaf prior, the single forest's, or under several forests the total the sharing forests divide, "the
   single-forest chain's leaf prior with one k for the group", as forest-door built it; a forest stating its own sd or df is
   sized by its element instead. A sampler-wide field (data, family part, sigma, DART, run settings, engine limits) keeps its
   meaning under every structure.
5. `family` keeps naming the likelihood. Several forests is a structure over GAUSSIAN, PROBIT or LOGISTIC, not a family value;
   MULTINOMIAL (8) is a family. Values are never renumbered: AUTO 0 is refused at C creation; 1 to 7 are created at 1.0;
   MULTINOMIAL and every value past 8, reserved for families appended later, return UNSUPPORTED at 1.0 ("this build creates no
   multinomial sampler from C" or "family %d is not one this build creates").
6. A field is read only under the families or structures that name it, and that set never shrinks: `numCategories` under ORDINAL
   at 1.0 and MULTINOMIAL later; `residualDf` under STUDENT; `shape` under NBINOM; `trials` under LOGISTIC; `y` and `offset`
   under every 1.0 family, not under MULTINOMIAL, which states the appended counts and category offset instead.
7. Nested arrays version by a stride, not a size per element: the parent states `forestStride`, the caller's
   `sizeof(dbarts_forest_spec)`, once; the build indexes by it and reads each element under invariants 1 to 3 at that size. The
   elements of one array share a type, so a size in each would repeat the stride; Win32's `SendInput(nInputs, pInputs, cbSize)`
   versions an array of structs the same way. A stride of 0 with `numForests` > 0 is INVALID_ARGUMENT.

What 1.0's validation refuses now, so the append is never a change of meaning: a nonzero byte past the known `structSize`
(invariant 3); MULTINOMIAL and any family value past 8 (5); a non-NULL `trials` off LOGISTIC (6), so the probit binomial that
dec-B567 leaves for later can be read under PROBIT without a field meaning something new; and nothing else, since every other
1.0 field already has its final reading. Placeholder fields are not shipped (see Calls made).

The later work is mostly exposure. From S2b the R path already builds several-forest and multinomial samplers through
`buildSampler` from the extension's `ForestRecord` array and `MultinomialRecord`, laid out as the sketch, and the equivalence
trio's BCF and multinomial baselines hold those routes bitwise. The append moves the two records' public prefixes into dbarts.h
as `dbarts_forest_spec` and the multinomial fields, adds `dbarts_forest_spec_init(element, size)` for bindings, and has
`dbarts_sampler_create` copy the caller's array into the extension at its stride before the same `buildSampler` call; the
R-only part (a sharer's share and a basis scale as first set, the anchor and unit) stays R's.

The two per-forest elements are designed side by side (dec-B639: "so a forest's reported facts mirror what creating it
states"). `dbarts_forest_info` ships at 1.0 with one field, `size_t numTrees`, the name, type, meaning and first position of
`dbarts_forest_spec`'s first field. Its rules are invariant 7's in the library-to-caller direction: the parent states the
array, its length and the caller's element size once (`forests`, `forestsLength`, `forestStride` in the facts struct, the
spec's `forests` and `forestStride` mirrored); the library writes element i at byte i times the stride, each field whose end
lies within the stride, and never a byte past it. A fact a later minor appends to the element takes `dbarts_forest_spec`'s
name, type and meaning where the spec states the same thing (a forest's `kind`, `numBasisColumns`, and the tree prior as it
now stands after a live restatement, `base` and `power`), and reads 0 where it is absent, so an older library's 0 is
"absent". The element reports what holds now; the spec element states what creation asks for; where they share a name the
values agree at creation.

The gate (S3): a tests/cpp target builds the library with `-DDBARTS_TEST_SPEC_APPEND`, under which dbarts.h appends the sketch
above to the spec, and the build stage honors it. A C99 translation unit compiled WITHOUT the define fills a 1.0-sized
description (structSize the 1.0 size) of a gaussian and a probit sampler; a second, compiled WITH it, fills the same values with
the append zeroed; both create through the appended build, and their draws equal the shipped build's at the same spec and seed,
bit for bit. The same target creates a two-forest sampler through the test append and compares it bitwise with the R-created
BCF fit of the bcf-equivalence scenario it copies, and hands the shipped build a description carrying a nonzero appended
field, which returns UNSUPPORTED. The two struct definitions never meet in one translation unit, and both consumers are C.
Under the same define the header appends a test field to `dbarts_forest_info` (`size_t testForestIndex`, the forest's
index plus one), which the appended library writes. The unit compiled WITHOUT the define reads the facts of the two-forest
sampler the appended unit created, through the appended library at the 1.0 stride: each element's `numTrees` is the forest's, and a sentinel the caller placed after the
last element survives, so the library wrote no field past the stride the caller gave. The unit compiled WITH it reads both
fields of each element at its own stride.

### Seeding

The spec takes either `hasSeed` 1 with `seed` (every 32-bit value valid, 0 included) and `chainSeeds` NULL - one generator
seeded from it hands each chain its seed, which is the `control@seed` path today and gives the same draws - or `chainSeeds`, one
per chain, used as they stand, which is how the R parse passes the seeds it draws from R's stream when the control states none.
R's draws are therefore unchanged on both paths. A spec with neither is refused (dec-B577), and a binding fills the seed from
its own environment's stream, as dbarts' R code fills it from R's.

### Refusals inside the shared code

(Revised 2026-12-13; Calls made, 8 and 50.) A refusal is a thrown `bartcore_bridge::Refusal`, an exception carrying a
`dbarts_status` (INVALID_ARGUMENT or UNSUPPORTED) and its message, deriving from `std::invalid_argument` so any catch that
reads `what()` reads today's text. The shared validators, twenty-two declared in R_interface_bartcore_common.hpp at
0db6eb9cb on 114 bridge and 22 flat lines by the second amendment's grep (threaded-chains added
`refuseChainOffsetRederivation` and dec-A426 `refuseSwappedResponse`), throw it where they call `Rf_error` today, with the
same text; `refuseCountOverCap` loses `[[noreturn]]`'s R raise the same way. Nothing at their call sites changes: since
dec-A426 every .Call entry and every `unwindProtect` body runs under `callRaisingExceptions`, which raises `what()` as an R
error once the unwind has run, and since dec-B787 every flat entry runs under its guard, which S3 turns into a status and the
thread's message. So no exception crosses an R frame by construction, as it did not before for an engine exception, and
the shared code needs no R header. The flat guard labels what it catches with the entry's name, which today's `Rf_error`
jumped past, so it raises a `Refusal` with its own words and no label; every other exception keeps the label (Calls made,
70).

What S2a must hold, since a thrown refusal reaches R by a different path from today's `Rf_error`. The seventh critique read
every `captureExceptions` site in R_interface_bartcore.cpp at 0db6eb9cb and found each encloses engine calls only, the
validators running in the parse before `createChainRngs` and before any `GetRNGstate` bracket (`validateColumnValues`
among them), and ran a refusal through a .Call body (probit setResponse) and an `unwindProtect` body (probit setData, a
weight of 2.5): each reached R bare, its call the R closure that made the .Call, `.Random.seed` unchanged. So S2a's check is a
recount, not new pins:

- The recount table. S2a's implementer writes, on the base S2a starts from, one row per validator call site (the 114 and
  22 lines, recounted by one rule): its function, its enclosing guard (`GuardedEntry`, an `unwindProtect` body's
  `callRaisingExceptions`, or the flat guard) and any catch site or `GetRNGstate` bracket between the call and that guard.
  Every row must show none between; a row that shows one is fixed in S2a (the catch passes a `Refusal` bare, or the call
  moves ahead of the bracket). The table goes in S2a's report and the reviewer re-derives five rows.
- The words. Every message pin holds; the full suite in one process is the gate.
- The protection stack. An exception unwinding past a `PROTECT` reaches `Rf_error`, whose jump resets the stack as
  today's did; rchk on the branch tip, as for every slice.

Where a refusal can meet a catch site and a bracket is S2b: `buildSampler`'s refusals run under `createSamplerOrRaise`, which
prefixes "sampler creation failed: " after the creation route's `PutRNGstate`. S2b makes it raise a `Refusal` bare and
shows each build-stage refusal unreachable from R or runs it before `createChainRngs` (Calls made, 63). bridge-rng-brackets
(dec-B792, board Backlog, not built) deletes the brackets that draw nothing and the hand catch sites around them; whichever
lands first, the other takes it as it stands ([Interaction with the other pending plans, and order](#interaction-with-the-other-pending-plans-and-order)).

Below the validators, `buildSampler` and the engine throw as before. The review checklist: no validator reaches R through a
catch site or bracket (the recount table), and the static check that no shared-core file includes an R header (S2a's
split) passes.

### Statuses

`dbarts_status`, an ABI enum generated like the others (`DBARTS_STATUS_LIST`), which main already holds with OK,
UNSUPPORTED and INVALID_ARGUMENT for the chain view (threaded-chains); S3 extends the list and removes
`DBARTS_SWAP_STATUS_LIST`. The header's rule: zero is success, any positive value is a success with a note, any negative
value a failure; codes may be added in a later minor, so a caller tests the sign and treats an unknown negative as a
failure.

| value | name | meaning |
|---|---|---|
| 0 | `DBARTS_OK` | done |
| 1 | `DBARTS_SCALE_KEPT` | setResponse or setOffset swapped and kept the transform in force (today's SWAP_SCALE_KEPT, 2) |
| 2 | `DBARTS_STOPPED` | a draw callback's or a sweep hook's positive return stopped a run on purpose (dec-B581; Calls made, 54) |
| -1 | `DBARTS_UNSUPPORTED` | the sampler cannot do this at all (today's capability 0) |
| -2 | `DBARTS_INVALID_ARGUMENT` | this call is wrong, or made on a sampler during its own run (dec-B902) |
| -3 | `DBARTS_OUT_OF_MEMORY` | an allocation failed or a size exceeds what can be addressed |
| -4 | `DBARTS_INTERRUPTED` | the build's poll stopped a run: an interrupt, or under R an error raised while polling (a time limit) |
| -5 | `DBARTS_CALLBACK_FAILED` | a draw callback or a sweep hook returned a negative value or threw a C++ exception (dec-B581) |
| -6 | `DBARTS_FAILED` | the engine could not complete the call; the message says why |
| -7 | `DBARTS_NOT_FINITE` | a sweep left a fitted value, sigma, a fitted variance or k's statistic not finite, or drew a linear leaf at a k too small for its values to be computed accurately (non-finite-sweep-check; dec-B949; Calls made, 53 and 64) |

Engine exceptions map by type: `bartcore_bridge::Refusal` to the status it carries; `bartcore::NonFiniteSweep` (a
`std::runtime_error`, non-finite-sweep-check) to NOT_FINITE, caught before the rest; `std::invalid_argument`,
`std::domain_error` and `std::out_of_range` to INVALID_ARGUMENT, `std::bad_alloc` and `std::length_error` to
OUT_OF_MEMORY, then any other `std::logic_error` to INVALID_ARGUMENT (S-A's run started inside its own run; caught after
`std::length_error`, which derives from it), the rest (the two prior-draw exhaustions among them) to FAILED. The map lives
in one place, the flat entries' guard ([The guard](#the-guard)). Predict's join (S3) rethrows a failed worker's exception
in its own category, an allocation failure as an allocation failure, with the message text it has today, so R's words hold
and a C caller sees OUT_OF_MEMORY.

Per entry. Under dec-B902 every entry that takes a sampler returns a status, its values by output argument or in the facts
struct; the entries that take none (the version pair, the token, `dbarts_lastErrorMessage`, `dbarts_statusString`) return
their value and cannot fail. Every sampler entry also returns INVALID_ARGUMENT, changing and writing nothing, when called
on a sampler during its own run, except `dbarts_sampler_getInfo`, a read of facts fixed for the run
([During a run](#during-a-run)); the table lists the other failures:

| entry | returns | can fail with | after a failure |
|---|---|---|---|
| `dbarts_sampler_create` | status, handle through an out pointer | INVALID_ARGUMENT, UNSUPPORTED (multinomial), OUT_OF_MEMORY, FAILED | `*sampler` NULL, nothing allocated |
| `dbarts_sampler_destroy` | status (was void; dec-B902) | only during a run | the handle as it was |
| `dbarts_sampler_run` | status | INVALID_ARGUMENT (structSize 0), INTERRUPTED, CALLBACK_FAILED, NOT_FINITE, OUT_OF_MEMORY, FAILED; STOPPED | the chains stand where they stopped, a valid state to run on from; this call's results discarded and the saved trees it wrote dropped, the store serving the earlier runs' draws it did not overwrite (S-A); after OUT_OF_MEMORY each chain's fits re-summed from its trees (S-A); after NOT_FINITE each chain holds what its last sweep drew, with k and the DART weights as that sweep found them (non-finite-sweep-check); after FAILED, valid to read and destroy |
| `dbarts_sampler_sampleTreesFromPrior` | status | FAILED (every draw of a tree left an empty leaf), OUT_OF_MEMORY | trees already drawn stand, the tree in flight settled (S-A); drawing again is valid |
| `dbarts_sampler_setResponse`, `setOffset` | status | UNSUPPORTED, INVALID_ARGUMENT (support, finiteness, updateScale refusals); SCALE_KEPT | unchanged |
| `dbarts_sampler_setSigma` | status | UNSUPPORTED (pinned), INVALID_ARGUMENT (not finite and positive) | unchanged |
| `dbarts_sampler_getSigmas` (new) | status | UNSUPPORTED (heteroscedastic, as R's getSigmas() returns NULL) | out untouched |
| `dbarts_sampler_setSweepHook` | status (was a capability int) | UNSUPPORTED (a coupling whose chains cannot hold their own offset; today's 0) | nothing registered or cleared |
| `dbarts_sampler_setDrawCallback` | status (was void; dec-B902) | only during a run | the registration as it was |
| `dbarts_sampler_getLatents` | status | UNSUPPORTED (augments nothing) | out untouched |
| `dbarts_sampler_predict` | status | UNSUPPORTED (blend undefined), INVALID_ARGUMENT (source, offset, empty store), OUT_OF_MEMORY | sampler unchanged, out unspecified |
| `dbarts_sampler_setTreeStorage` | status | OUT_OF_MEMORY | the store empty, as any change of storage leaves it |
| `dbarts_sampler_printTrees` | status | INVALID_ARGUMENT (an index out of range) | nothing printed |
| `dbarts_sampler_setNumThreads` | status (was void; dec-B902) | only during a run | unchanged |
| `dbarts_sampler_setVerbose` | status | INVALID_ARGUMENT (printEvery 0) | unchanged |
| `dbarts_sampler_getInfo` (new, dec-B615, dec-B639) | status; succeeds during a run | INVALID_ARGUMENT (structSize 0 or below the first release's; a non-NULL `forests` with `forestsLength` above 0 and a `forestStride` below the first release's element size, 0 included) | info and the caller's array untouched |
| `dbarts_sampler_spec_init`, `dbarts_sampler_info_init` (take no sampler) | status | INVALID_ARGUMENT on a structSize below the first release's | untouched |
| the version pair, the token, `dbarts_lastErrorMessage`, `dbarts_statusString` (take no sampler) | value | nothing | - |
| the chain view's setOffset, setSigma, drawSharedLevelShift | `dbarts_status` (was an int holding one; Calls made, 55) | as today: INVALID_ARGUMENT, UNSUPPORTED | as today |

The message: `const char* dbarts_lastErrorMessage(void)`, the message of the most recent call on this thread that returned a
negative status, a capability probe included, valid until the next failing call on the thread; a success leaves it
(dec-B572). A message that says the call was wrong (INVALID_ARGUMENT, UNSUPPORTED) names the entry, as today
(`"dbarts_sampler_run: results.structSize is 0 - ..."`, error-style.md's R7): it is read by the programmer who made the
call. A message that reports how a run ended (INTERRUPTED's error text, CALLBACK_FAILED, NOT_FINITE, OUT_OF_MEMORY and
FAILED from a run or a prior draw) names no entry and counts chains and sweeps from 1, as non-finite-sweep-check's sentence
does: through `DBARTS_R_CHECK` it is the error an R user of stan4bart reads, which dec-B920 keeps free of internal names and
dec-B931 has count from 1. A value the caller passed (a forest or tree index refused by printTrees) is quoted as passed,
from 0 (Calls made, 56). The header states the rule in `dbarts_lastErrorMessage`'s block in one sentence, word for word as
the maintainer ratified it (dec-A564, call 56: "(a) but keep the message simple"):

> Run-end messages count chains and sweeps from 1; indices count from 0.

The record
is a fixed thread-local buffer, so writing it never allocates; every failing call overwrites it, with the empty string when no
message could be formed (memory ran out before one was), so an empty message always belongs to the latest failure. The record
also notes, for INTERRUPTED under R, whether the poll consumed an interrupt or an error, which the R raise reads.

The words: `const char* dbarts_statusString(int status)` (dec-B579), fixed words per status, as zlib's `zError`, SQLite's
`sqlite3_errstr` and libcurl's `curl_easy_strerror` give. It cannot fail, needs no handle and no thread record, and returns
static strings:

| status | words |
|---|---|
| `DBARTS_OK` | `success` |
| `DBARTS_SCALE_KEPT` | `success; the response transform was kept` |
| `DBARTS_STOPPED` | `stopped by a callback` |
| `DBARTS_UNSUPPORTED` | `not supported by this sampler` |
| `DBARTS_INVALID_ARGUMENT` | `invalid argument` |
| `DBARTS_OUT_OF_MEMORY` | `out of memory` |
| `DBARTS_INTERRUPTED` | `interrupted` |
| `DBARTS_CALLBACK_FAILED` | `a callback failed` |
| `DBARTS_NOT_FINITE` | `a sweep left values that are not finite or not accurate` (Calls made, 64, dec-B959) |
| `DBARTS_FAILED` | `the sampler could not complete the call` |
| any other | `unknown status` |

A binding names its exceptions from it, and it is the text a caller falls back on when `dbarts_lastErrorMessage()` is empty.
The table is generated from `DBARTS_STATUS_LIST`, whose X-macro gains the words beside each value, so a status cannot be added
without its words, and the words are folded into the hash with the values.

Two things stay as they are, because a status cannot carry them: the stub view's handshake, consumer code in an R-only view,
still raises; and the slow-count warning and non-finite-sweep-check's k-divergence warning go out through the build's warning
routing, last, as now (under R R's classed warnings, `dbartsSlowCountWarning` and `dbartsKDivergenceWarning`, evaluated from
the namespace on the holder's carrier, which `options(warn = 2)` can still turn into a jump; standalone, a line on standard
output). approximate-draws adds a third, the flat run's close-call warning (R's `dbartsCloseCallWarning` through
`warnOnCloseCalls`, at most once per sampler, raised after the k-divergence warning; built on approximate-draws-s2, not on
main), which goes the same way: if that feature merges first, S3 moves it with the slow-count warning and this list holds
three; if this plan merges first, approximate-draws' S5 sends it through the routing S3 built (Calls made, 14). A draw
callback's R error on an inline run under R stays R's jump too ([The draw callback](#the-draw-callback)).

### The guard

dec-B787 put the flat API's conversion in one guard, `GuardedApiEntry`, applied where R_interface.cpp registers each entry
with `R_RegisterCCallable`, "written so that it returns a status once the neutral engine lands". S3 does that, and moves
it from the registration into the entry: a program linking the standalone build calls `dbarts_sampler_run` itself, with no
registration between, so the guard must be the exported symbol (Calls made, 51). Each entry's body becomes an internal
function, and its `extern "C"` definition is generated from `DBARTS_C_API_LIST` as the guard over that body, in the R-free
flat file; R_interface.cpp registers the exported symbols as they are.

What the guard does for an entry is read from a trait in the flat file, `entryKind<Name>`, which replaces today's
`returnsStatus` table (Calls made, 61): VALUE (takes no sampler, returns its value, cannot fail: the version pair, the
token, `lastErrorMessage`, `statusString`), STATUS (takes no sampler, returns a status: create, `spec_init`, `info_init`),
SAMPLER (takes a sampler, refused during its run), RUN_READ (getInfo alone: answers during a run) and NULL_OK (destroy:
a NULL handle is OK). The primary template is left undefined, so an entry added to the list without a kind fails the
build. Per call, the guard:

1. for SAMPLER, RUN_READ and NULL_OK, refuses a call made during the sampler's own run with INVALID_ARGUMENT, writing the
   thread's message (`"dbarts_sampler_setOffset: called during this sampler's run; a sweep hook changes its chain through
   the chain view"`), except RUN_READ, which answers from the run's snapshot ([During a run](#during-a-run));
2. runs the body in a try block that first catches `bartcore_host::PendingJump`, then every exception, mapping each as
   [Statuses](#statuses) has, its message written to the thread's record;
3. after the try block has closed, so that no frame of the body is left: for a caught `PendingJump`, calls
   `bartcore_host::resumeJump(token)`, which does not return; for a finished run, emits the run's warnings through the
   build's warning routing ([Statuses](#statuses), the slow-count and k-divergence warnings, and approximate-draws'
   close-call warning once that feature is in);
4. returns the body's status.

`PendingJump` is an R-free, opaque exception holding a `void*` token (Calls made, 60). The R build's callback unit,
src/host_r.cpp, throws it where it turns R's unwind into a C++ one today: the `R_UnwindProtect` cleanup around an inline
draw callback or sweep hook ([The draw callback](#the-draw-callback)), the token being the continuation `UnwindJump` holds
now; its `resumeJump` calls `R_ContinueUnwind` on it. The standalone build never throws it, and its `resumeJump` aborts.
So an inline callback's R error still reaches R as its own error, after every frame of the run is destroyed, as
`callRaisingExceptions` gives it today, and no C++ exception leaves an `extern "C"` entry into a C caller's frames (consumer.c,
stan4bart's `R_UnwindProtect`). An R warning that `options(warn = 2)` turns into an error jumps from step 3, from the guard's
frame alone, which owns nothing by then: it holds the status and the run's warning carrier, both trivially destructible.

### During a run

dec-B902: "During a run, reads of facts fixed for the run succeed; every other entry returns the invalid-argument status and
changes nothing. The deferred R error raised after the join is retired." The one read is `dbarts_sampler_getInfo`. Its
facts come from the sampler's shape, which reads chain 0's forest calibration, k included, and chain 0's worker writes k
every sweep when k is sampled; so a hook on chain 1 reading the live shape races chain 0. During a run getInfo therefore
answers from a snapshot of the info and the per-forest elements, which the run takes on the calling thread before the
workers start and drops after the join (Calls made, 52). `numSavedSamples` needs nothing more: the store's count is written
only after the join and by setters, so the snapshot holds the count as the run began. The rest - predict, printTrees,
getSigmas and getLatents among the reads, since they read what chains change - return INVALID_ARGUMENT. What goes: the
holder's misuse record, the run's raise of it after the join on the flat route and on R's own routes ($run,
bartcore_runWithCallback; dec-A508's calls 1, 3 and 4), its tests/cpp pin of the record cleared at the post-join load and
test-capi.R's arms that read the R error; what replaces them: each entry's INVALID_ARGUMENT read from a draw callback and
from a sweep hook, at one and two threads, and getInfo's values read there, the two-thread getInfo arm run with k sampled
under ThreadSanitizer. The header's DURING A RUN paragraph becomes four sentences: the rule, the one read (pointing to
`numSavedSamples`' comment for the saved-draw count), that a hook changes its own chain through the view, and that a stub
consumer resolves every entry it will call during a run on the main R thread first, since a stub's first call resolves
through R (the header's stub paragraph). The saved-draw count's sentence is the maintainer's, ratified with call 52
(dec-A564, "(a)"), and stands word for word, once, in the comment of `dbarts_sampler_info`'s `numSavedSamples`, where a
reader of the field meets it, as the close-out's check drafted it (Calls made, 68):

> During a run, numSavedSamples counts the draws stored before the run; the run's draws are counted once it returns.

dec-B902 names the cost: a hook ignoring the status is no longer told.

### The non-finite sweep

non-finite-sweep-check makes a sweep that leaves a value not finite, or (since dec-B949) draws a linear leaf that
rounding sets, stop the run with `bartcore::NonFiniteSweep`, and the flat run raise R's `dbartsNonFiniteSweepError` from its fields after the join. Under this plan the flat run returns
NOT_FINITE, its message the engine's sentence ("the fit stopped at chain 2, sweep 31: ..."), and the thread's record keeps
the exception's fields (chain, sweep, grow, quantity) beside the message, as it keeps the poll's note for INTERRUPTED. Under
R, `dbarts_R_raiseStatus(DBARTS_NOT_FINITE)` raises the same classed condition the flat run raises on nfsc-plan, evaluating
R's `stopNonFiniteSweep` on those fields with no call: it chooses R's condition and forwards neutral text and numbers,
which dec-B578 allows. stan4bart's user sees what nfsc-plan gives him today. A binding raises its own error class from the
status (Calls made, 53).

### The draw callback

dec-B581 makes the callback's return sign decide, and catches what a callback throws on every thread and in every build. The
contract, which replaces the RETURN and RAISING paragraphs of `dbarts_draw_callback` today:

- RETURN. 0 continues. A POSITIVE return stops the run on purpose: every chain stops at its next sweep boundary and
  `dbarts_sampler_run` returns STOPPED, a positive status, with this call's results discarded and the saved trees it wrote
  dropped, the store serving the earlier runs' draws it did not overwrite, exactly as on the interrupt path (S-A's guard in
  [`Sampler::run`](../../src/bartcore/sampler.hpp), landed, which the header already states for a nonzero return). A NEGATIVE return
  reports the callback's own failure: the run stops the same way and returns CALLBACK_FAILED, the message
  `the draw callback for chain %zu returned %d`, the chain counted from 1 (Calls made, 56). When chains return differently
  in one sweep, a failure wins over a stop, and the lowest failing chain is the one named, so the status does not depend on
  thread timing.
- EXCEPTIONS. A C++ exception escaping the callback is caught AT THE CALL, on the main thread and on every worker, in the R
  build and the standalone one, and the run stops and returns CALLBACK_FAILED with `the draw callback for chain %zu threw:
  <what()>` (`an exception not derived from std::exception` where there is no `what()`). An R package sees it through
  `DBARTS_R_CHECK` as an R error with that message. Today the bridge's safety net catches one on every thread and hands it
  back to R as an error carrying its `what()` (threaded-chains); stan4bart's callback and hook are `noexcept` and catch
  their own, recording the failure and returning negative, which is the BINDING rule below.
- R ERRORS. Under R, on an inline run (min(numThreads, numChains) <= 1), the callback MAY raise an R error: the call is made
  under `R_UnwindProtect`, the jump becomes a C++ unwind at the callback (the build unit's `PendingJump`), every frame to the
  entry is destroyed, and the entry's guard resumes R's jump after its try block ([The guard](#the-guard)), as now; the run returns nothing, and the sampler is left as a stop leaves it. From a worker an R
  raise stays undefined, as now: the header says to return negative instead.
- A BINDING catches its own exception in its wrapper, keeps it in the context, returns -1, and re-raises it once the run returns
  CALLBACK_FAILED, as C callbacks from Python are written; libgit2's callbacks abort with a negative value the call returns.

The catch is in the build's callback unit (src/host_r.cpp beside the `R_UnwindProtect` leaf, standalone/host_standalone.cpp's
plain call), shared by the inline call and the worker trampoline, so one wrapper serves every thread. About 40 engine and bridge
lines, as the ruling estimated; the three-way stop record (continue, stop, failure with chain, which callback, and value or
text) replaces today's one stop flag.

The sweep hook (threaded-chains) follows the same contract, since its return already follows the draw callback's sign rule
(Calls made, 54): a positive return makes the run return STOPPED, a negative one CALLBACK_FAILED with `the sweep hook for
chain %zu returned %d`, an escaping exception CALLBACK_FAILED with `the sweep hook for chain %zu threw: <what()>`, and the
stop record names the callback that ended the run. Its R rule stays stricter: no R call of any kind. Its call goes through
the same unit, under `R_UnwindProtect` on an inline run as the draw callback's is, so an R error out of a hook, which its
contract forbids, unwinds to the entry as a `PendingJump` and is resumed by the guard as the draw callback's is, where today it leaves the run in flight for
good (board item capi-unwind-protect, its sweep-hook arm; Calls made, 57). The compiled fit callback (`dbarts_fit_callback`)
is R's, called through R's run, and keeps its contract; its reserved positive return is not given STOPPED's meaning here.

### Threads

A handle is used by one thread at a time; distinct handles may be used at once from distinct threads; under the R build, `run`,
`sampleTreesFromPrior` and `printTrees` stay main-R-thread-only (the poll, R's warning, and printing through `Rprintf`), and every other entry may be called from any
thread once `predict` no longer allocates through `R_alloc`. That is the contract C libraries with handles state (libcurl: a
handle in one thread at a time, different handles in different threads; SQLite's multi-thread mode: any thread, no connection in
two at once), and what a Python binding that releases the GIL around predict on a thread pool would assume. `predictPartition`
becomes `thread_local`: predict writes it and the test hook reads it on one thread, so the hook still works under R and two
handles predicting on two threads no longer race (see Calls made for keeping the main-thread rule instead).
`testFitPartition` stays as it is: relaxed atomics, no race, read by nothing that answers.

### Build-time math, printing and interrupts (S1, landed; S3 for the poll)

One preprocessor switch, `DBARTS_HOST_STANDALONE`, defined by the standalone recipe and never by the R package's Makevars, so
the R build compiles as it does today.

As built (dec-A260; the bullets below are the design it followed): the six names live in
[nmath.h](../../src/include/external/nmath.h), which stats.h's convenience names sit over; four of R's headers are needed
under `MATHLIB_STANDALONE` and reduced (Rmath.h, Rconfig.h, R_ext/RS.h, R_ext/Print.h, 395 lines), not eight; a prefix header
stands in for R's config.h and renames every symbol the copy defines, the build failing if one escapes; the copy is 6,329
lines, byte-identical to CRAN's R-4.6.2 source; misc builds through its own Makefile from another directory (vpath); R's
unused chi-squared probability went. The review added the `standalone-config` check, which on the first x86 leg found
configure's SSE4.1 macro never defined (fixed on main, no draw moving), and flag checks of every ext_ name in the standalone
driver. Under R the shared library differs from main's before S1 only in two print-pointer stores in its initializer and one
data offset in five run instantiations.

A seventh name, as frequency weights' S3 adds `ext_lchoose` (S1's review gave the recipe): R 4.6.2's choose.c, 158 lines, whose
callees the copy already holds; three renames in prefix.h (`choose`, `lchoose`, `Rf_lfastchoose`); the reduced Rmath.h's
`choose` and `lchoose` declarations restored; `ext_lchoose` in both branches of nmath.h; `Rf_lchoose` in the `r-math-symbols`
list once the engine calls it; the clean recipe and the README. Its grid, about 3,000 points: integer n from 0 to about 1e7
with k at 0, 1, n/2, n - 1 and n; k > n and k < 0 giving -Inf; every k for small n; non-integer and negative n; NaN. No
non-integer k: R's rounding warning goes through `Rf_warning`, which ends the test binary. The nbinom research plan's pchisq
is the same size (pchisq.c, its pgamma already copied).

- Math: src/include/external/stats.h gains the six names with every flag spelled: `ext_pnorm(x, mu, sd, lowerTail, logP)`,
  `ext_qnorm`, `ext_dnorm(x, mu, sd, logP)`, `ext_dt(x, df, logP)`, `ext_qt(p, df, lowerTail, logP)`, `ext_qchisq`. Under R each
  is a macro for the Rmath name the code calls today (`Rf_pnorm5` and so on), so the object code is the same; standalone each is a
  macro for a renamed copy, `dbarts_nmath_pnorm5` and so on. The existing convenience names (`ext_quantileOfNormal`, ...) are
  defined over them. A slim src/include/external/nmath.h declares the six without pulling Rmath.h, for random.c, which today
  declares two by hand. model.hpp's fourteen direct calls become the ext_ names.
- The copy: standalone/nmath/, a new top-level directory listed in .Rbuildignore, so neither the package build nor the tarball
  sees it. It holds the closure of the six in R 4.6.x's nmath (4.6.2 probed: 25 files, 5,963 lines, bd0.c to toms708.c, with
  nmath.h and dpq.h), unedited except a force-included prefix header that renames every external symbol so a program that also
  links libRmath sees no clash; reduced copies of the R headers it needs (four as built, 395 lines);
  and a README naming the R version, the file list, R Core's copyright and the GPL (>= 2), the package's own license. It is
  compiled with `MATHLIB_STANDALONE` and `-include errno.h`. Since it is not in the tarball, DESCRIPTION gains no author or
  Copyright field. The pin moves when the reference build's R moves minor, and the probe below is rerun then.
- Printing: src/include/external/io.h maps `ext_printf` and `ext_fflush_stdout` to `Rprintf` and `R_FlushConsole` under R as
  now; standalone, to `printf` and `fflush(stdout)`. standalone/io_standalone.c gives `ext_printMessage` and
  `ext_issueWarning` ("Warning: " first) on standard output, as dec-A74 has it ("standard output for a standalone build"), and
  `ext_throwError`, which prints there, flushes and calls `abort()` (its two callers are unreachable invariants, an unknown
  generator kind). The misc pointers and their five installers go (dec-A74, dec-C04).
- R's generators: the parts of randomBase.c that use `unif_rand`, `norm_rand`, `.Random.seed` and `set.seed` compile under R
  only; the Mersenne Twister and the rest compile everywhere.
- Interrupts and the callback leaf (S3): a unit per build, src/host_r.cpp (the R_ToplevelExec poll and its record, the
  R_UnwindProtect leaf, the slow-count warning, `dbarts_R_raiseStatus`, all moved from the bridge; compiled into dbarts.so) and
  standalone/host_standalone.cpp (no poll, a plain call to the callback with C++ exceptions caught). A binding supplies its own
  unit in its own build, as dec-A74 has it for printing.
- Configuration: the standalone recipe cannot run configure, which reads `R CMD config`. standalone/config/ holds checked-in
  config.hpp, misc/config.h, external/config.h and misc/types.h for a C++20 compiler on a 64-bit POSIX system, written from the
  `.in` files as the `.win` variants are and kept in step by tools/check-win-drift.R, extended to that set. Their SIMD settings
  are configure's choice on the reference host, and the recipe builds misc through misc's own Makefile with the flag variables
  configure would pass (its per-file ISA flags: partition_avx2.c at the AVX2 flag, partition_sse4_1.c at SSE4.1, and the
  rest), so the standalone kernels are the R build's and the bitwise standalone-versus-R gate holds on the kernels too.
- The recipe: a tests/cpp target (tests/cpp is already build-ignored) that compiles the engine, src/C_interface.cpp,
  src/sampler_build.cpp, the misc and external sources, and standalone/ with `-DDBARTS_HOST_STANDALONE`, standalone/config ahead
  of src/ on the include path and no R include path, into objects under tests/cpp/build-standalone/, never into src/, where a
  later `R CMD INSTALL` would link a stray object into dbarts.so; it links no libR. It is the recipe a binding copies; nothing
  else is shipped.

### The flat entry file without R

src/C_interface.cpp and the shared helpers it calls move off R: `R_alloc` scratch becomes owned vectors, `R_finite` becomes
`std::isfinite`, the shared validators return refusals ([Refusals inside the shared code](#refusals-inside-the-shared-code)), and
R_interface_bartcore_common.hpp splits into an R-free core header (holder, `Refusal`, validators, `buildSampler`) and the
SEXP-facing declarations that stay R-only.

### Handles

A C-created handle is owned by its caller: `dbarts_sampler_destroy` frees it whole, engine and holder, and the handle is then
gone, so a second destroy is the double free C's `free` is. An R-owned handle behaves as today: destroy releases the engine, the
R object keeps the holder, and a second destroy does nothing. The holder records which it is.

### The sigma getter

`dbarts_sampler_getSigmas(const dbarts_sampler*, double* out)` writes each chain's current residual sd on the original response
scale, numChains values, as `$getSigmas()` returns them ([`bartcore_getSigmas`](../../src/R_interface_bartcore.cpp)): the pinned
value on the fixed-unit-scale families, and UNSUPPORTED, writing nothing, on a heteroscedastic sampler, where R returns NULL.
The facts struct's `usesVarianceForest` predicts that refusal, as it predicts setSigma's, and the NaN in every draw's sigma
and in `results.sigma` there, which S-B landed (dec-B601, dec-A270).

### The sampler's facts (dec-B615)

One struct, filled by one call, in place of the eleven one-fact entries (the eight counts, `kIsSampled`, `usesDart` and
`family`), with dec-B601's variance forest and the Student-t residual as fields of their own, and each forest reported
through the caller's array of per-forest fact structs at a stated element size (dec-B639, which ruled open call 8 as (d)):

```c
typedef struct dbarts_forest_info_t {  /* one forest's facts; no size field: the parent states the stride */
  size_t numTrees;             /* the forest's tree count; dbarts_forest_spec's first field */
  /* 1.0-0 field boundary: appends go below, never above */
} dbarts_forest_info;
#define DBARTS_FOREST_INFO_INIT { 0 }

typedef struct dbarts_sampler_info_t {
  size_t structSize;           /* the caller sets it: sizeof(dbarts_sampler_info) as compiled */
  size_t forestsLength;        /* the caller sets it: elements its array holds; the first min(this, numForests) are written */
  size_t forestStride;         /* the caller sets it: sizeof(dbarts_forest_info) as compiled; the INIT macro sets it */
  dbarts_forest_info* forests; /* the caller's array, NULL none: forest f at byte f * forestStride */
  size_t numObservations;
  size_t numPredictors;
  size_t numTestObservations;
  size_t numChains;
  size_t numForests;           /* 1; 2 on BCF; K on multinomial; a variance forest is not counted */
  size_t numSavedSamples;      /* its comment carries call 52's ratified sentence (see During a run) */
  size_t numFittedValuesPerObservation;  /* F */
  size_t numVariableCountForests;        /* V */
  int family;                  /* a dbarts_family, 1 to 6 or 8: never AUTO, never STUDENT */
  int kIsSampled;              /* a run writes results.k: k drawn under the model as it now stands */
  int usesDart;
  int usesVarianceForest;      /* dec-B601: sigma is NaN, setSigma and getSigmas UNSUPPORTED */
  int usesStudentResidual;     /* a Student-t residual: a run writes results.residualDf */
  /* 1.0-0 field boundary: appends go below, never above */
} dbarts_sampler_info;
```

- The entry: `dbarts_status dbarts_sampler_getInfo(const dbarts_sampler* sampler, dbarts_sampler_info* info)`, with
  `DBARTS_SAMPLER_INFO_INIT` (every member spelled, structSize and forestStride set to the caller's sizes, the rest zero)
  and `dbarts_sampler_info_init(info, structSize)` for bindings, as dec-B582 gives the description; the function sets
  structSize and zeroes the rest, `forestStride` included, since it cannot know the element size the binding compiled
  (Calls made, 47). The direction is `dbarts_results`': the caller sizes, the library writes each value field whose end lies
  within `structSize` and never writes the four caller fields. A `structSize` of 0 or below the first release's is
  INVALID_ARGUMENT with `info` untouched (`dbarts_sampler_getInfo: info.structSize is 0 - set it to
  sizeof(dbarts_sampler_info) (e.g. dbarts_sampler_info i = DBARTS_SAMPLER_INFO_INIT)`).
- The forests (dec-B639): with `forests` NULL or `forestsLength` 0 no element is written and the other fields are. Otherwise
  `forestStride` must be at least the first release's element size, `sizeof(size_t)`, else INVALID_ARGUMENT with nothing
  written (`dbarts_sampler_getInfo: info.forestStride is 0 - set it to sizeof(dbarts_forest_info)`, or `info.forestStride %zu
  is smaller than any dbarts_forest_info`); the checks come before any write. Then for each f below min(`forestsLength`,
  `numForests`) the library writes, at byte f times `forestStride`, each element field it knows whose end lies within
  `forestStride`, by `memcpy` so a stride a binding computed need not be aligned, and leaves every other byte of the array:
  the elements past `numForests`, and the tail of each element past the fields it knows. A caller that hands a short array
  reads `numForests` in the same call and calls again with a longer one. A single-forest caller hands an array of one.
- Zero means absent, in this direction: a caller built against a later header that initialized with the INIT reads 0 in a
  field the installed library does not know, so every field appended after 1.0 is defined so that 0 is what a library
  predating it implies (no such feature), invariant 1 of the description read the other way. The same holds per element: the
  library never writes past the fields it knows, so the caller zeroes each element (`DBARTS_FOREST_INFO_INIT`, or zeroed
  memory) and reads 0 in a field an older library left.
- It reads the values as they stand at the call (`SamplerBase::shape` and `numTreesInForest`, nothing cached), so a caller
  reads it again after a call that changes one: a run (`numSavedSamples`), setTreeStorage (the store emptied), R's data and
  test conduits (`numObservations`, `numTestObservations`; a binomial sampler's setData under dec-B628 and, once dec-B640's
  slice lands, a multinomial one's among them), and R's setLeafPrior, setModel and setForest (`kIsSampled`, which S-B made
  follow the model: `Sampler::kIsSampled` reads chain 0's forest calibrations, dec-A270). The header names those; every other
  field is fixed for the sampler's life as far as traced (setForest and setVarianceForest refuse `n.trees` by name, so an
  element's `numTrees` holds; see Not verified).
- During a run (dec-B902) it is the one entry that answers, from a snapshot the run takes on the calling thread before its
  workers start, since the live facts read chain 0's k, which chain 0's worker writes ([During a run](#during-a-run)).
  Read from a sweep hook or a draw callback it writes the same values as before the run, `numSavedSamples` included (the
  store's count moves only after the join); read again after the run it gives the run's count. The header says so in
  the field's comment, in the ratified sentence ([During a run](#during-a-run)).
- No latent-kind field at 1.0 (dec-B768): a caller derives what the latents are from `family` and `usesStudentResidual`,
  as getLatents' paragraph says. The header says, in about five lines beside `DBARTS_FAMILY_LIST` (the capi-sampler-info
  item's agent call, following dec-B768), that family values may be added in a minor version after 1.0 and that a caller
  treats a family value it does not know as one it does not support.
- `family` keeps the one-fact entry's meaning: a Student-t sampler reports GAUSSIAN with `usesStudentResidual` 1, as dec-B615
  has the residual a field of its own (its option (c), reporting STUDENT, was not taken), while a C caller creates one with
  `family = DBARTS_FAMILY_STUDENT` (Calls made, 21); the header says both. `usesStudentResidual` reads
  the response kind's record and `usesVarianceForest` the capability object (sampler-core-and-family-records SC1 to SC3).
- The hash: the struct folds as `dbarts_draw` does, its field count, the size_t and pointer fields by offset in pointer units
  and the five ints by name, declaration position and width, since an int's offset in pointer units is not one number on
  every platform; `dbarts_forest_info` folds the same way, its field count and `numTrees` by offset. `DBARTS_C_API_LIST`
  gains `dbarts_sampler_getInfo` and `dbarts_sampler_info_init` and loses the eleven; the element adds no entry.
- The prose that names a removed entry names the field instead: the contract's VALUE list (the version accessors remain),
  the forest paragraph (an index past the last forest is INVALID_ARGUMENT on printTrees, the counts read from the elements'
  `numTrees`),
  `dbarts_results`' F, V and the k, varprobs and residualDf conditions, `dbarts_draw`'s LAYOUT, predict's draw count and
  printTrees' bounds, setSigma's paragraph and S-B's sigma sentence (`usesVarianceForest`), getSigmas.
- What it replaces owes nothing: the eleven entries never shipped and 0.9-34 had no C header (compatibility is owed to shipped
  versions only, dec-B461). A stan4bart binary built against today's header fails at its first removed call with
  `R_GetCCallable`'s "not provided" error, its stubs resolving by name; S4's port merges with the main feature. treatSens
  calls none of them.

### The header diff

The list after the change, against main 0db6eb9cb's (prose and Doxygen are listed after it; the four entries marked V take
no sampler and return their value, every other non-void return is a `dbarts_status`, dec-B902):

```c
#define DBARTS_C_API_LIST(X) \
  X(int, dbarts_apiMajorVersion, (void), ())                                   /* V */ \
  X(int, dbarts_apiMinorVersion, (void), ())                                   /* V */ \
  X(uint64_t, dbarts_apiHash, (void), ())                                      /* V */ \
  X(const char*, dbarts_lastErrorMessage, (void), ())                          /* V, new */ \
  X(const char*, dbarts_statusString, (int status), (status))                  /* V, new, dec-B579 */ \
  X(dbarts_status, dbarts_sampler_spec_init, \
    (dbarts_sampler_spec* spec, size_t structSize), (spec, structSize))        /* new */ \
  X(dbarts_status, dbarts_sampler_create, \
    (const dbarts_sampler_spec* spec, dbarts_sampler** sampler), (spec, sampler)) /* new */ \
  X(dbarts_status, dbarts_sampler_destroy, (dbarts_sampler* sampler), (sampler)) /* was void, dec-B902 */ \
  X(dbarts_status, dbarts_sampler_run, \
    (dbarts_sampler* sampler, size_t numBurnIn, size_t numSamples, dbarts_results* results), \
    (sampler, numBurnIn, numSamples, results))                                 /* was void */ \
  X(dbarts_status, dbarts_sampler_sampleTreesFromPrior, (dbarts_sampler* sampler), (sampler)) /* was void */ \
  X(dbarts_status, dbarts_sampler_setDrawCallback, \
    (dbarts_sampler* sampler, dbarts_draw_callback fn, void* context, unsigned int channels), \
    (sampler, fn, context, channels))                                          /* was void, dec-B902 */ \
  X(dbarts_status, dbarts_sampler_setSweepHook, \
    (dbarts_sampler* sampler, dbarts_sweep_hook fn, void* context), (sampler, fn, context)) /* was int 1/0 */ \
  X(dbarts_status, dbarts_sampler_setResponse, \
    (dbarts_sampler* sampler, const double* y, int updateScale), (sampler, y, updateScale)) /* was int */ \
  X(dbarts_status, dbarts_sampler_setOffset, \
    (dbarts_sampler* sampler, const double* offset, int updateScale), (sampler, offset, updateScale)) /* was int */ \
  X(dbarts_status, dbarts_sampler_setSigma, (dbarts_sampler* sampler, double sigma), (sampler, sigma)) /* was int */ \
  X(dbarts_status, dbarts_sampler_getSigmas, \
    (const dbarts_sampler* sampler, double* out), (sampler, out))              /* new, dec-A73 */ \
  X(dbarts_status, dbarts_sampler_getLatents, (const dbarts_sampler* sampler, double* out), (sampler, out)) /* was int */ \
  X(dbarts_status, dbarts_sampler_predict, \
    (dbarts_sampler* sampler, const dbarts_predictor_source* xTest, const double* offsetTest, \
     size_t numThreads, double* out), (sampler, xTest, offsetTest, numThreads, out)) /* was int */ \
  X(dbarts_status, dbarts_sampler_setTreeStorage, \
    (dbarts_sampler* sampler, int keepTrees, size_t numSamplesToStore), \
    (sampler, keepTrees, numSamplesToStore))                                   /* was void */ \
  X(dbarts_status, dbarts_sampler_printTrees, (... unchanged parameters ...), (...)) /* was void */ \
  X(dbarts_status, dbarts_sampler_setNumThreads, \
    (dbarts_sampler* sampler, size_t numThreads), (sampler, numThreads))       /* was void, dec-B902 */ \
  X(dbarts_status, dbarts_sampler_setVerbose, \
    (dbarts_sampler* sampler, int verbose, size_t printEvery), (sampler, verbose, printEvery)) /* was void */ \
  X(dbarts_status, dbarts_sampler_info_init, \
    (dbarts_sampler_info* info, size_t structSize), (info, structSize))       /* new, dec-B615 */ \
  X(dbarts_status, dbarts_sampler_getInfo, \
    (const dbarts_sampler* sampler, dbarts_sampler_info* info), (sampler, info)) /* new, dec-B615 */
  /* removed (dec-B615): numObservations, numPredictors, numTestObservations, numChains, numTrees, numSavedSamples,
     kIsSampled, usesDart, family, numFittedValuesPerObservation, numVariableCountForests */

/* the chain view's operations return the status type (Calls made, 55) */
#define DBARTS_CHAIN_VIEW_OPS(X) \
  X(dbarts_status, setOffset, (dbarts_chain_view* view, const double* offset)) \
  X(dbarts_status, setSigma, (dbarts_chain_view* view, double sigma)) \
  X(dbarts_status, drawSharedLevelShift, (dbarts_chain_view* view, double precision, \
                                          double location, double* shift))

/* the status list carries each status's fixed words, read by dbarts_statusString */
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
  X(DBARTS_NOT_FINITE, -7, "a sweep left values that are not finite or not accurate")

/* the R view only (DBARTS_USE_STUBS), dec-B578 */
#define DBARTS_C_API_R_LIST(X) \
  X(void, dbarts_R_raiseStatus, (dbarts_status status), (status))
#define DBARTS_R_CHECK(call) \
  do { dbarts_status dbarts_s_ = (call); if (dbarts_s_ < 0) dbarts_R_raiseStatus(dbarts_s_); } while (0)

/* dbarts_draw_callback keeps its type; its return now has three meanings (dec-B581) */
typedef int (*dbarts_draw_callback)(void* context, const dbarts_draw* draw);  /* 0 go, > 0 stop, < 0 failed */
```

Types: `DBARTS_STATUS_LIST` extended from main's three statuses to ten, its values and words for the three unchanged (the list
already takes three arguments with its own enumerator macro, and the library's word table expands the third), and moved
above `dbarts_draw_callback` so every signature can name `dbarts_status`; `DBARTS_SWAP_STATUS_LIST` and `dbarts_swap_status`
removed;
`DBARTS_WEIGHTS_TYPE_LIST` and `dbarts_weights_type` added; `dbarts_sampler_spec` and `DBARTS_SAMPLER_SPEC_INIT` added;
`dbarts_sampler_info` and `DBARTS_SAMPLER_INFO_INIT`, and before them `dbarts_forest_info` and `DBARTS_FOREST_INFO_INIT`
(dec-B639), added ([The sampler's facts (dec-B615)](#the-samplers-facts-dec-b615)); in
`dbarts_predictor_source` the field `denseChannels` (per column, k >= 0 double column k of `denseValues`, k < 0 code column ~k
of `denseCodes`, NULL every dense column in `denseValues` at `columnSources[j]`) is added above the boundary beside `denseCodes`
and `numDenseCodeColumns`, which move above it too, and the kind-selected reading of `columnSources` for a dense column goes
(dec-B124): the struct then is the engine's [`PredictorSource`](../../src/bartcore/data.hpp) field for field, `columnTypes` and
`categoryCounts` read at creation and checked and ignored by predict. `DBARTS_PREDICTOR_SOURCE_INIT` and
`dbarts_dense_predictor_source` follow. `dbarts_results`, `dbarts_draw`, `dbarts_column_type`, `dbarts_leaf_model` and
`dbarts_family` keep their layout and values (the family and leaf enums gain a reader in the spec), unless the
maintainer rules approximate-draws' close-call field before S3: then `dbarts_results` gains it at its end under that
plan's recommended option, or the info struct under its other (Calls made, 44 and S3).

Main's header at 26fef62a9 differs from 0db6eb9cb's in comments only (a `git diff` of the two shows no line outside a
`///` comment): non-finite-sweep-check's two run paragraphs, the linear leaves' stop added to the first (dec-B949),
and logistic-family S0's chain-view sentences. The list, the types and the token above are unchanged by them.
approximate-draws-s2 (dd4736aba, in build) adds one more comment paragraph to `dbarts_sampler_run`, the close-call
warning's, and nothing else in the header: no entry, no field of `dbarts_results` or of any struct.

`dbarts_R_raiseStatus` raises, never returns, and writes no words of its own (dec-B578): it chooses R's condition and forwards
text it reads through the neutral calls. For INTERRUPTED it re-raises the condition the poll consumed: R's interrupt condition as
the flat run raises it today, or an R error whose text is `dbarts_lastErrorMessage()`, where the R build's poll recorded the R
condition's own message (a time limit's "reached elapsed time limit"). For any other negative status it raises
`Rf_error("%s", m)`, m being `dbarts_lastErrorMessage()`, or `dbarts_statusString(status)` when that is empty, except
NOT_FINITE, for which it raises `dbartsNonFiniteSweepError` from the thread record's fields as
[The non-finite sweep](#the-non-finite-sweep) has it. Its list is folded into the hash and stubbed only under
`DBARTS_USE_STUBS`.

Prose: the contract block's error paragraph is rewritten from "An Rf_error means THIS call is wrong ... longjmps" to the status
rule and the table above; dec-A32's two meanings become "an entry that takes no sampler returns its value and cannot fail; every entry that takes a
sampler returns a status" (dec-B902); THE
HANDLE gains the C-created origin and its lifetime; the thread paragraph states [Threads](#threads); the RETURN and RAISING
paragraphs of `dbarts_draw_callback` are replaced by the four of [The draw callback](#the-draw-callback) (RETURN, EXCEPTIONS,
R ERRORS, A BINDING), and the WORKER-thread paragraph says to return negative; `dbarts_sampler_run`'s interrupt, callback-stop
and slow-count paragraphs follow the statuses, the stop paragraph naming STOPPED and CALLBACK_FAILED; `dbarts_statusString` and
`dbarts_lastErrorMessage` document the fallback, `dbarts_lastErrorMessage`'s block carrying call 56's ratified sentence
on counting ([Statuses](#statuses)); `dbarts_sampler_predict` drops "main-R-thread-only ...
R_alloc"; DURING A RUN becomes [During a run](#during-a-run)'s four sentences, pointing to `numSavedSamples`' comment,
which carries call 52's ratified sentence, the "an entry without a status ... raises an R
error here" sentences in `dbarts_sampler_run` and the hook's and callback's blocks going; the sweep hook's RETURN names
STOPPED and CALLBACK_FAILED and its R-error sentence says the run unwinds ([The draw callback](#the-draw-callback));
setSweepHook's "A CAPABILITY STATUS: 1, or 0" becomes UNSUPPORTED; the chain view's paragraphs keep their statuses, typed;
non-finite-sweep-check's two paragraphs (the error, which since dec-B949 also names the linear leaves' stop, and the
k-divergence warning) name NOT_FINITE and the warning routing, as does approximate-draws' close-call paragraph if that
feature merged first;
`DBARTS_FAMILY_LIST`'s block gains the family-growth sentences (dec-B768); `dbarts_sampler_getLatents` keeps latents-first's sentence (dec-B586: the values the last sweep's trees were drawn
from) and gains frequency weights' sentence on a frequency row's latent (dec-B564's note); every
per-entry "raises" becomes the status it returns; the spec's block states invariants 1 to 7 of the forward-compatibility
section, the reserved family values and the zero-tail rule; the eleven one-fact entries' docs go, the info struct's block
taking their sentences (S-B's kIsSampled sentence among them, and its "re-reads dbarts_sampler_kIsSampled before sizing it"
in `dbarts_results`' paragraph becoming a re-read of the info struct) and every cross reference re-pointed to its fields;
`dbarts_forest_info`'s block states the stride rule, the zeroed element and the mirror of the creation element
([The sampler's facts (dec-B615)](#the-samplers-facts-dec-b615)); `dbarts_draw_callback` says a run started from inside it on its own
sampler returns INVALID_ARGUMENT. The text S-A and latents-first landed (a stopped run drops the saved trees it wrote, an
allocation failure leaves the chains runnable, the draws that open a sweep) and S-B's (the channels a callback receives,
sigma NaN under a variance forest, no "host" for the caller) is carried into the status form as it stands. S-B's docs-10 share
left no "host" in dbarts.h (a grep at 7e7edb526 finds none), so the release map's host-wording item has nothing left for S3;
the new prose says "the caller" or "the code that runs the BART sampler inside a larger sampler", never "host". About
+800/-330 lines in the header, which is 1,460 lines at 0db6eb9cb.

The hash: [`dbarts_foldLayout`](../../src/C_interface.cpp) gains the spec's size and every field's name and offset in pointer
units, as `dbarts_results`, and `DBARTS_STATUS_LIST` (values and words) and `DBARTS_WEIGHTS_TYPE_LIST` join the enum fold;
`dbarts_statusString` enters the hash as a list entry like any other; both tokens are re-baked
([`dbarts_apiSignatureToken`](../../src/C_interface.cpp) and the literal). Several by-value doubles in the spec make its offsets
differ by platform in pointer units, as `dbarts_draw`'s do, so the spec folds as `dbarts_draw` does: field count, and doubles by
name, position and width. The info struct folds the same way, its ints by name, position and width, and `dbarts_forest_info`
by its field count and offsets; the INIT macros are not folded, as `DBARTS_RESULTS_INIT` is not. tools/check-api-hash.sh is
unchanged and still skips (no release tag).

Development binaries: a stan4bart or treatSens binary built against today's header still loads against the new dbarts, since
the version pair stays 1/0 and neither defines `DBARTS_REQUIRE_EXACT_ABI`. A stan4bart binary then stops at its first fit, at
`dbarts_sampler_numChains`, a removed accessor its stub resolves by name and `R_GetCCallable` no longer finds (dec-B615
removes them), with R's "function 'dbarts_sampler_numChains' not provided by package 'dbarts'". A treatSens binary calls
none of them and runs, but every failure the old library raised now comes back as a status it ignores: an interrupt or a
time limit is swallowed (its test-08-interrupt.R would fail); after NOT_FINITE, FAILED or OUT_OF_MEMORY it reads
`results.train`, which the run did not write, as draws; and a refused response swap goes unseen. Its return-type changes
(void or int to the int-sized enum) are compatible at the call. Only shipped versions are owed compatibility (dec-B231), so
nothing guards this: S4's ports merge right after the main feature, S4 and revdep-smoke build both from source, and any
development install of either is rebuilt from source, never from a cached binary. See [ABI events and rebuild order](#abi-events-and-rebuild-order).

### ABI events and rebuild order

The header changes in comments several times on this plan's way to the release, and once in what a consumer compiles
against, so a user rebuilds once:

1. non-finite-sweep-check, LANDED (dec-A563): two comment paragraphs in `dbarts_sampler_run`; the token did not move
   (comments are not folded). The linear leaf's rounding check (dec-B949, landed with dec-A577) added a clause to the
   first, comments only. No rebuild.
2. stan4bart's logistic-family S0, LANDED (50fd38d74, dec-A567; Calls made, 62): two sentences of the chain view's
   prose, which the hash does not fold; its draws move only for a logistic sampler whose hook calls the shared level
   move, which before it returned UNSUPPORTED. No rebuild of a released consumer.
3. This plan's S2a and S2b (dec-A653), and after them sampler-core-and-family-records SC1 to SC3: no header line, no
   token move. No rebuild.
4. approximate-draws' merge, before or after item 5: one comment paragraph in `dbarts_sampler_run` (the close-call
   warning), no token move, as built on approximate-draws-s2 at dd4736aba. No rebuild. A close-call field, if ruled
   (Calls made, 44), is no event of its own: it lands in item 5's header.
5. This plan's second merge, the header stage (S3): the one ABI event. The token moves once, the version pair stays
   1/0 (dec-B424). S2b's spec struct stays in src/spec_internal.h until then and moves to dbarts.h with S3's changes, so no
   intermediate header is on main.
6. Right after it, S4's two ports merge: stan4bart (CRAN's only reverse LinkingTo) and treatSens (ours, dec-B501).

The order a user rebuilds in: install dbarts from the merge; reinstall stan4bart from its ported main (a stale binary stops
at its first fit, naming `dbarts_sampler_numChains`); reinstall treatSens from its ported master (a stale binary runs but
swallows interrupts and failures); bartCause, bairrtt and every reverse import link nothing and need no rebuild, bartCause's suite running
against the rebuilt stan4bart. The joint CRAN submission ships dbarts 1.0-0 and stan4bart against the one header. A later
change to dbarts.h before the freeze (the freeze's re-bake, release-freeze-sanitizers) repeats steps 5 and 6 with no
source change in either consumer unless the header's text changes a call.

## Refusals

R's words do not change: every refusal an R user can reach is raised by the R parse before the spec is filled, or by the
shared stage with the text it has today, and the tinytest pins hold them. Two inputs S2a answers differently than main are
calls 73 and 75, and hand-written slots S2b refuses are call 80. New words reach a C caller of `dbarts_sampler_create` or `dbarts_sampler_spec_init` only, read back through
`dbarts_lastErrorMessage`, each prefixed with the entry's name (R7):

- `spec is NULL`; `spec.structSize is 0 - set it to sizeof(dbarts_sampler_spec) (e.g. dbarts_sampler_spec s =
  DBARTS_SAMPLER_SPEC_INIT)`, to which S3 adds `, or dbarts_sampler_spec_init(&s, sizeof s)` with the function;
  `structSize %zu is smaller than any dbarts_sampler_spec`;
- `the response is NULL`; the support rule's existing words, family by family; then, where no family's rule speaks,
  `the response must be finite`;
- `family 0 (AUTO) is not a family; state a dbarts_family from GAUSSIAN to STUDENT` (INVALID_ARGUMENT); `this build creates no
  multinomial sampler from C` and `family %d is not one this build creates` (UNSUPPORTED, for 8 and every value past it);
- `spec is larger than this build knows and byte %zu past its end is not zero` (UNSUPPORTED);
- `weightsType %d is not a dbarts_weights_type`; the frequency and precision refusals in frequency weights' words;
- `trials is read under DBARTS_FAMILY_LOGISTIC only; family %d takes no trial counts`; the binomial count refusals (successes
  above the trials, a negative or fractional count) in frequency weights' words;
- `a gaussian, Student-t or aft sampler needs a finite positive sigmaEstimate`; `sigmaPriorDf must be finite and positive,
  and sigmaPriorScale not negative`; and one sentence for each other number the engine could not run, in
  [`refuseBadPriors`](../../src/sampler_build.cpp) and [`refuseBadRun`](../../src/sampler_build.cpp) (Calls made, 80);
- `numChains must be at least 1`; `printEvery must be at least 1`; `no seed: set spec.hasSeed and spec.seed, or
  spec.chainSeeds`;
- the source refusals of `translateSource` with this entry's name, the test source's under `xTest`;
- `block tree counts must sum to numTrees`; and the engine's own creation refusals (leaf covariates, variance forest, monotone
  with a proposal mix, storage single), worded as the engine words them, with the entry's prefix.

The sizes print through `%lu` and a cast (Calls made, 79).

The build stage also repeats, in its own words, a refusal the R parse raises first in R's: S-D's variance calibration
(dec-A264's models-01: a variance forest of two or more trees under a chi-squared residual prior of df 2 or below), `a
variance forest of %zu trees needs sigmaPriorDf above 2`, which no 1.0 description reaches (the variance forest is an append)
and the extension's variance group does. `dbarts_sampler_getInfo` and `dbarts_sampler_info_init` refuse a `structSize` as
the spec's entries do (`info.structSize is 0 - ...`, `structSize %zu is smaller than any dbarts_sampler_info`), and getInfo a
`forestStride` below the first release's element size where it would write an element (`info.forestStride is 0 - set it to
sizeof(dbarts_forest_info)`, `info.forestStride %zu is smaller than any dbarts_forest_info`). Every sampler entry but
getInfo called during its sampler's own run returns INVALID_ARGUMENT with `<entry>: called during this sampler's run; a
sweep hook changes its chain through the chain view` (dec-B902), a run started inside its own run among them, in place of
S-A's engine words, which the guard now preempts.

The run's callback failures (CALLBACK_FAILED), with no entry prefix and the chain counted from 1 (Calls made, 56): `the
draw callback for chain %zu returned %d`; `the draw callback for chain %zu threw: %s`; `the draw callback for chain %zu
threw an exception not derived from std::exception`; and the same three for `the sweep hook`. A deliberate stop (STOPPED) is
not a failure and writes no message. NOT_FINITE's message is the engine's sentence from non-finite-sweep-check, unchanged.
Every status's fixed words are the `dbarts_statusString` table above, which is also the text of a failure that left no
message.

## RNG class

Neutral on the R build, by construction and by gate:

- S1, landed, changed which macro spells each math call, not which function runs: under R every `ext_` name is the Rmath
  symbol the code called before, which the trio bitwise and the `r-math-symbols` check confirmed. S2a, S2b and S3 move code
  without changing what is computed or in which order the generators are touched; the one place order could move, the chain seeds, keeps both of today's paths (one seed through a seed generator, or seeds drawn
  from R's stream) and passes them through the spec unchanged.
- Proven by: the equivalence trio bitwise with `--strict-coverage` against the baselines the MANIFEST names as current at the
  branch's base, counting the "identical draws (same RNG stream)" lines ([Gate hygiene](README.md#gate-hygiene)), on the
  reference build and again on the shipped build; the four seeded-drift snapshot files on the reference build; the full tinytest
  suite in one process, every message pin unchanged; tests/cpp; and the x86 leg, recording the base tip on the box and comparing
  --bitwise there (the arm64 baselines are cross-host only on x86). A new arm proves the two creation routes agree: under R, a
  sampler created by `dbarts_sampler_create` from the spec the R parse would fill, and the R-created one, give the same draws bit
  for bit (consumer.c).
- The standalone build. The critic's probe compiled R 4.6.2's nmath closure with clang at R's flags (-O2, contraction on) and
  compared it with this R's Rmath on 17,304 points over the six routines and their flag combinations: every value bitwise equal.
  With contraction off, qnorm differed by up to 6 ulp, qt 10 and qchisq 32. So the copy is compiled with R's own C flags on the
  reference host, and gated there bitwise against Rmath on that grid (a tests/cpp suite in the libR-linked target), and the
  standalone consumer's draws equal the R-created sampler's bit for bit at the same spec and seed. Off the reference host the
  grid is gated at a relative difference of 1e-13 and the consumer's draws by the equivalence harness's statistical z. As
  built, S1's grid (36,093 points from its own generator, every flag pair) held bitwise per routine on the reference build and
  on the x86 leg alike; the floor, about 450 ulp, catches only gross errors there, so small ones are caught by the bitwise gate
  on arm64 macOS, which CI's cpp-tests runs on every push.

## Ruled

The maintainer ruled open calls 1 to 7 of this plan on 2026-11-03, and added two rulings it now builds (dec-B579 and the words
clause of dec-B578); the numbers are the plan's open-call numbers, which the ledger's records cite. Item 8 was ruled on
2026-11-06 from the fourth review, outside this plan's calls, and revises item 1's accessors; item 9 is this plan's open call
8, the one choice item 8 left to it that a caller sees, ruled on 2026-11-07:

1. dec-B571: in the shipped header only an entry that can fail returns a status; the counts and the other accessors return their
   value, and numTrees moves to a status since its forest index can be out of range. The maintainer: "For the host-neutral
   decision, use (a)." Revised by dec-B615 (item 8): the counts and the facts are no longer entries of their own; and by
   dec-B902 (item 10): every entry that takes a sampler returns a status.
2. dec-B572: a C caller reads a failure's message from `dbarts_lastErrorMessage()`, the last failing call's on the calling
   thread; a capability probe that fails overwrites an earlier message, which the header states. The maintainer: "For
   host-neutral decision 2, use (a)."
3. dec-B575: C creates the middle of the model in 1.0 - every family, constant leaves, the standard tree prior and DART, weights
   and their reading, offset, test predictors and run settings - and the 1.0 shape must already admit several forests and
   multinomial as an append. The maintainer: "You can do (b), but it would be a good time to make sure that whatever is
   necessary for (c) will be forwards compatible. Basically, make sure we're ready to do (c) when the time comes." The plan
   answers it in [Forward compatibility with several forests and multinomial](#forward-compatibility-with-several-forests-and-multinomial).
4. dec-B582: the description is one struct the caller fills, led by `structSize`, with `DBARTS_SAMPLER_SPEC_INIT` for C and
   `dbarts_sampler_spec_init(spec, sizeof *spec)` for bindings that cannot expand a macro; its field order is fixed at 1.0 and
   grows only at the end, the several-forest append coming as an array of element structs at a stated stride, with an element
   initializer. The maintainer: "I think a struct with a size field."
5. dec-B577: the creation entry refuses a description with no seed, saying so, and a binding fills the seed from its own
   environment's stream. The maintainer: "Use (a)."
6. dec-B578: `DBARTS_R_CHECK(call)`, backed by one R-only entry, raises a failure as an R error, an interrupt as R's interrupt
   and a time limit as its error; "the R helper only chooses R's condition and forwards text it reads through the neutral
   calls, and writes none of its own." The maintainer: "For the host-neutral engine call, you can use (a), but if there is any
   translation of error codes into strings, I assume that that might also want to be platform independent too, right?"
   Built in [The header diff](#the-header-diff).
   - dec-B579, from that question: `const char* dbarts_statusString(int status)`, fixed words per status, which cannot fail,
     returns fixed words for an unknown status, and is the fallback of a binding and of `DBARTS_R_CHECK` when a failure left
     no message. The maintainer: "Yes, makes sense. Do (a)." Built in [Statuses](#statuses).
7. dec-B581, revising the call: the callback's return sign decides - 0 continues, a positive return stops on purpose and the run
   returns STOPPED, a negative return returns CALLBACK_FAILED with the value in the message - and a C++ exception escaping a
   callback is caught at the call on every thread and in every build and returned as CALLBACK_FAILED with its `what()`; an R
   error raised in the callback on a single-threaded run under R stays R's jump. The maintainer: "Use your revised
   recommendation." Built in [The draw callback](#the-draw-callback).
8. dec-B615, from the critique of the fourth review's slice S-B, which found no entry saying whether a run writes
   results.residualDf: the header describes a sampler through one struct led by structSize, with an initializer macro and
   function as dec-B582's description has, filled by one entry that reads the current values; it carries every count and fact
   the one-fact entries report, dec-B601's variance forest and the Student-t residual as fields of their own; its field order
   is fixed at 1.0 and grows only at the end; the one-fact entries are removed, stan4bart's calls moving to it in the same
   landing. "The entry's and struct's names, and how the per-forest tree counts are carried, come with the plan." The
   maintainer: "Yes, let's do that." Built in [The sampler's facts (dec-B615)](#the-samplers-facts-dec-b615), S3 and S4; the names are
   Calls made, 38, the tree counts item 9.
9. dec-B639, open call 8 (how the facts struct carries each forest's tree count): the facts struct carries the forest count
   and a pointer to the caller's array of per-forest fact structs, with their count and element size, versioned as the
   sketched several-forest creation array is (invariant 7, a stride stated once by the parent); the call fills each element
   up to the count the caller gave, at the size the caller compiled, and leaves the rest; at 1.0 an element holds a forest's
   tree count, and later per-forest facts append to the element under the header's size rules; the element's shape is
   designed beside the sketched `dbarts_forest_spec`, so a forest's reported facts mirror what creating it states. The plan
   had recommended (a), a caller's array of tree counts with its length. The maintainer asked "Is (d) inevitable, based on
   planned work?", was shown that no plan or TODO schedules creating several-forest samplers from C and that a per-forest
   array appended later would report a forest's tree count twice, and ruled: "Let's just do (d) now, and think ahead." Built
   in [The sampler's facts (dec-B615)](#the-samplers-facts-dec-b615) and
   [Forward compatibility with several forests and multinomial](#forward-compatibility-with-several-forests-and-multinomial), S3 and S4;
   the names and the remaining details are Calls made, 45 to 49.

10. dec-B902 (2026-12-10, from the threaded-chains landing's call 1, revising dec-B811 and dec-A508's call 1): every flat
    entry that takes a sampler returns a status, its values by output argument or in the facts struct; during a run reads of
    facts fixed for the run succeed and every other entry returns the invalid-argument status and changes nothing; the
    deferred R error raised after the join is retired. The maintainer: "Let's do your revised recommendation." Built in
    [Statuses](#statuses), [The guard](#the-guard) and [During a run](#during-a-run), S3 and S4; the one read and its
    saved-draw count are Calls made, 52.
11. dec-B768 (2026-11-10): no latent-kind field in the facts struct at 1.0; a caller derives it from the family and the
    Student-t field. The maintainer: "(b)". With it, the capi-sampler-info item's agent call: the header says family values
    may grow in a minor version and an unknown value is treated as unsupported. Built in
    [The sampler's facts (dec-B615)](#the-samplers-facts-dec-b615), S3.
12. dec-B787 (2026-11-10, with dec-A426's guards on every R entry and `unwindProtect` body): the flat API converts
    exceptions at one guard, "written so that it returns a status once the neutral engine lands". The maintainer: "I
    guess that argues for catching what we can on dbarts' side". Built: the guard on main; this plan turns it into the
    status conversion and moves it into the exported symbols ([The guard](#the-guard), Calls made, 51), and S2a throws its
    refusals to the guards (Calls made, 50).
13. dec-B920 (2026-12-11): text a user sees is plain, with no internal names. Applied to the messages that reach an R user
    through `DBARTS_R_CHECK` (Calls made, 56) and to every new header sentence a binding's author reads.
14. dec-B931 (2026-12-12): indices count from 0 in C and C++ and from 1 in R, and messages shown in R count from 1. The
    header's indices stay 0-based; a run's failure messages count chains from 1 (Calls made, 56).
15. dec-A564's marks (2026-12-13 close-out, its calls C46 to C53): call 52 ratified, "(a)", with the header sentence
    "During a run, numSavedSamples counts the draws stored before the run; the run's draws are counted once it
    returns."; call 56 ratified, "(a) but keep the message simple", read as the header sentence kept short, "Run-end
    messages count chains and sweeps from 1; indices count from 0.", said back to him; calls 51, 53, 54, 55, 57 and 58
    kept, not flagged by either lens (dec-B871). Built in [During a run](#during-a-run) and [Statuses](#statuses), S3.
16. dec-B949 (2026-12-15, landed with dec-A577; narrowed for bart() by dec-B955): a linear leaf whose values rounding,
    not the data, would set stops the fit with the non-finite check's error, naming that cause. On main it is
    `bartcore::NonFiniteSweep` with the quantity `linearLeaves`, so the flat run returns NOT_FINITE for it as for a value
    not finite, and R raises the same class; its status words are Calls made, 64.

## Calls made

1. The vendored set is the closure of all six routines the engine and the support library call, not the four TODO names: qt
   ([`forestMapEntry`](../../src/bartcore/combiner.hpp)) and qchisq at 0.5
   ([`ChiKHyperprior::medianOfChi`](../../src/bartcore/model.hpp)) arrived after the ruling and are read at creation and at live
   restatements (setLeafPrior, and coefficient-prior-live's `$setForest(amplitude = )`, built). Built so in S1. Alternative:
   compute them on R's side as the residual prior's quantile is, which cuts the copy by about 4,000 lines but adds an
   R-resolved number to every live
   restatement entry and makes a pure function of the prior the caller's. dec-B85's words, "a copy of R's routines kept in the
   support library", fit the copy.
2. The switch is one preprocessor macro, `DBARTS_HOST_STANDALONE`, that only a standalone build defines. Alternative: a configure
   option, which the R build does not need and Windows' checked-in Makevars would have to mirror.
3. The copy keeps R's file layout unedited and renames symbols by a force-included prefix header. Alternative: edit the names in
   place, which makes the next refresh from R a diff to hand-merge.
4. Everything only a standalone build compiles (the copy, io_standalone.c, host_standalone.cpp, the config headers) lives in a
   build-ignored top-level standalone/ directory. Alternative: keep it in src/ and set `OBJECTS` in Makevars.in and
   Makevars.win, then name R Core in DESCRIPTION (`Authors@R` or a `Copyright:` field) for the copy the tarball would carry;
   more to maintain for code no R user runs. Nothing in the R build needs the copy.
5. The standalone build's math gate is bitwise at R's own flags on the reference host and a 1e-13 relative floor elsewhere, the
   copy pinned to R 4.6.x. Alternative: a fixed ulp bound everywhere, which the probe shows is either too loose to catch a wrong
   flag (2 ulp passes nothing at contraction off, so it fails; 32 passes a miscompile) or too tight for another compiler.
6. The shipped spec is one struct and the R-only parts an internal extension beside it, both read by one build stage. Alternative:
   one internal spec of which the shipped struct is a projection; two homes for the same fields, the drift dbartsSpec() was made
   to end.
7. Every route passes the one translate stage: the engine routes through `buildSampler`, the data handle through the spec's
   predictor part. Alternative: leave the handle and multinomial routes on their own parse, keeping two translate stages against
   dec-B124's one.
8. (Superseded on 2026-12-13 by call 50, once dec-A426's guards had landed.) Refusals are values wherever they can meet an
   R frame, exceptions only below `buildSampler` and the engine, each caught once per route before any R call. Alternative (the first draft): a thrown `Refusal` everywhere, which needs a catch inside about 60
   R bridge call sites' frames and fails silently (an exception through `unwindProtect`) wherever one is missed.
9. Exception types map to statuses as in [Statuses](#statuses), with FAILED for what is neither an argument nor an allocation.
   Alternative: name -6 INTERNAL_ERROR, which mislabels the prior-draw exhaustion, a data and prior condition, as a bug.
10. Predict's join rethrows in the failing worker's own category with today's text. Alternative: leave it a `runtime_error`, so
    a C caller sees FAILED for an allocation failure.
11. Two handles may be used at once from two threads, and `predictPartition` becomes `thread_local`. Alternative: keep predict
    main-thread-only under every build; free, but "the main thread" means nothing to a C program, and a binding predicting with
    several samplers on a thread pool would race on one global without a word in the header.
12. When chains of one run end differently, a callback failure wins over a deliberate stop and the lowest failing chain index is
    named. Alternative: report whichever chain's callback returned first, which makes the status and its message depend on
    thread timing.
13. The poll's consumed error is INTERRUPTED with the error's message and a note on the thread's record, so the R raise restores
    it as an error. Alternative: a separate status for "an error raised while polling", a code that only the R build can return.
14. The slow-count warning goes through the build's warning routing, raised last as today. Alternative: a status note, which no
    ruling asks for and dec-B167 left open. (2026-12-17) The same holds for non-finite-sweep-check's k-divergence warning
    and approximate-draws' close-call warning: S3 moves the close-call warning with the others if that feature merged
    first, and approximate-draws' S5 routes it through S3's routing if this plan merged first ([Statuses](#statuses)).
15. Standalone messages, warnings and the abort path print to standard output, as dec-A74 says. Alternative: warnings on standard
    error, conventional for C tools but against the ruling's words.
16. The return type is the enum `dbarts_status`, so a status entry's type says it is one. Alternative: `int`, as the swap status
    is today; the enum costs nothing on R's platforms, none of which builds with short enums.
17. `dbarts_sampler_getSigmas` is named after `$getSigmas()` and refuses where R returns NULL. Alternative: write NaN on a
    heteroscedastic sampler; a status is how this header says "no such channel" (getLatents).
18. A C-created handle is freed whole by `dbarts_sampler_destroy` (dec-B112). Alternative: a second entry, `dbarts_sampler_free`,
    which keeps "a second destroy is a no-op" for both origins at the cost of an entry whose only use is to differ.
19. The verbose creation summary stays in the R bridge (it prints the residual prior's quantile, which the spec does not carry); a
    C-created sampler prints only run progress. Alternative: move it into the build stage, which changes R's printed summary
    unless the quantile rides the spec as well.
20. The specification states a family; AUTO is refused at C creation. Alternative: dispatch on the response shape as R's empty
    family string does, which consumer-spec-surface.md records as silently wrong for aft and logistic.
21. Student-t is `family = DBARTS_FAMILY_STUDENT` with `residualDf`, mirroring the enumeration's existing meaning. Alternative:
    GAUSSIAN with a finite `residualDf`, as the engine's options hold it, which gives the STUDENT enumerator no use at creation.
22. The spec holds the resolved weights reading, two values. Alternative: a third value, "the family's own", which would put a
    second resolution of dec-B564's NULL in the engine beside R's.
23. A seed is stated by `hasSeed`, every 32-bit seed valid. Alternative: 0 as "no seed", which takes a valid seed from R users'
    `control@seed` path.
24. The standalone build is a tests/cpp recipe with checked-in config headers, not a shipped library or a CMake project.
    Alternative: a top-level build for a libdbarts, a maintained surface with no consumer yet; or a configure run, which needs R.
25. The two static_asserts that no shape or source field owns storage stay, and `Refusal` gains one: the R parse still raises
    around them.
26. S1 is its own feature (landed so); the rest is two merges, S2a and S2b first (dec-A653), the header change landing whole
    in S3 so stan4bart and treatSens rebuild once. Alternative: S1 on the main branch, which holds a byte-neutral change
    with no dependency behind forest-door.
27. Under several forests the 1.0 tree prior fields are not read; every forest states its trees in its element, while the 1.0
    leaf prior fields keep their one meaning, the model's leaf prior the sharing forests divide, as forest-door built it.
    Alternatives: (i) the 1.0 tree fields are forest 1's, the array holding forests 2 onward, which makes the array's first
    element differ from the rest and puts one forest's settings in two places; (ii) they are defaults each element inherits
    where it leaves a field unset, which needs an "unset" value for every element field and makes a forest's value depend on
    two places, the drift dbartsSpec() ended.
32. The status words live beside the values in `DBARTS_STATUS_LIST`, so the table is generated and a status cannot be added
    without its words. Alternative: a separate switch in the library, which can fall behind the list.
33. The thread's message record is overwritten by every failure, empty when none could be formed. Alternative: leave the last
    message in place when a failure cannot write one, which shows a stale, unrelated message beside the new status.
34. The callback catch sits in the build's callback unit, one wrapper for the inline call and the worker trampoline.
    Alternative: a catch in each of the engine's call sites, several places to keep alike, and an engine that would then know
    the callback's failure text.
28. A nested array versions by one stride on the parent. Alternative: a `structSize` in each element, which repeats one number
    per element and lets elements of one array disagree, a state with no meaning.
29. Forward compatibility rests on "zero means absent" and on refusing a nonzero byte past the known size, with no placeholder
    fields at 1.0. Alternative: ship `numForests`, `forestStride` and `forests` now, refused unless zero; it fixes their names,
    types and order before the element is designed, for a guarantee the zero-tail rule already gives.
30. K is the 1.0 field `numCategories`, read under ORDINAL at 1.0 and MULTINOMIAL later. Alternative: a separate appended K for
    multinomial, two fields for "the number of response categories".
31. The R path builds several-forest and multinomial samplers from extension records laid out as the sketched append from S2b,
    so the append exposes a tested route. Alternative: keep the R path's own records and translate at the append, a second
    layout and a second test of it later.
35. approximate-draws' latent sampler setting gets no 1.0 field. Its shape is ruled (dec-B593): a method by name, NULL the
    automatic rule (dec-B590's per-row rule until the defaults study, the study's after, dec-B592), and a separate tolerance
    read only by an approximate method; the names are settled at that plan's S5. It is a setting of how the sampler draws,
    beside the move settings dec-B575 leaves for an append, and its zeros read as R's NULL and the default tolerance, so the
    append is a plain one under invariants 1 to 3; a C caller at 1.0 gets the automatic rule, the default an R user gets.
    The call holds in either order (revised 2026-12-17; the sixth amendment assumed approximate-draws merged first). If
    approximate-draws merges first, S2b carries the method and the tolerance into the extension's public-shaped part, laid
    out as the append will ship. If this plan merges first, S2b carries nothing for approximate-draws, whose names are its
    S5's, and that plan's S5 adds the method and the tolerance to the spec layout's extension as an append under
    invariants 1 to 3 (about 40 lines and 2 hours with the warning's routing, call 14, priced in its S5). Alternative: a
    1.0 field now, freezing names the maintainer settles at that plan's S5.
36. (Revised by call 50: it throws a `Refusal` like the other validators.) `refuseCountOverCap`, the `[[noreturn]]` helper
    beneath `enforceBinaryWeightPolicy` and `validateResponseSupport`, returns a refusal value in S2a like the other
    validators (nineteen on frequency weights' tip), its R sites wrapped. Alternative: leave it raising, which keeps an
    `Rf_error` inside two validators the R-free core holds, so the flat entries and the standalone build could not compile them.
37. `trials` is a 1.0 field read under LOGISTIC only and refused elsewhere, in frequency weights' form (`y` the successes, NULL a
    0/1 response). Alternative: ignore it off LOGISTIC, as `weightsType` is ignored without weights; but a `trials` given to a
    probit sampler states a model the build does not fit, and refusing it is what lets a later probit binomial read it.
38. The names (dec-B615 leaves them to the plan): the struct `dbarts_sampler_info`, the entry `dbarts_sampler_getInfo`, as
    `getSigmas` and `getLatents` read a sampler, and `DBARTS_SAMPLER_INFO_INIT` and `dbarts_sampler_info_init`, as the
    description's. The two new facts are `usesVarianceForest`, dec-B601's own name, and `usesStudentResidual`, beside
    `usesDart`. Alternative: `dbarts_sampler_describe`, which reads as making a description to create from, the spec's job.
39. The struct carries `numForests`, which no one-fact entry reports (`dbarts_draw` does, inside a run), since the tree counts
    are read against it and a several-forest sampler built from R is otherwise not countable from C before a run.
    Alternative: leave it to `dbarts_draw`, so a caller of a BCF sampler sizes nothing per forest until its first draw.
40. `family` keeps the one-fact entry's meaning, never STUDENT, and `usesStudentResidual` says a Student-t residual is in
    force, while creation takes `DBARTS_FAMILY_STUDENT` (call 21); the header states the pair. Alternative: report STUDENT,
    dec-B615's option (c), not taken.
41. Field order: the caller's fields first, then the counts in today's entry order with `numForests` after `numChains`, then
    the int facts, so the size_t block folds by offset and the ints by name. Alternative: every fact as a size_t, folding as
    `dbarts_results` does, which spells a yes-or-no as a count.
42. Fields appended after 1.0 read 0 from a library predating them, through the INIT's zeroes, so each is defined so that 0
    means what that library implies. Alternative: the library writes its own size into `structSize`, as `dbarts_draw` does,
    which changes an input the caller passes again on its next read.
43. A plain `std::logic_error` (S-A's run started inside its own run) maps to INVALID_ARGUMENT, caught after
    `std::length_error`. Alternative: FAILED by the catch-all, which tells a caller who called the entry wrongly that the
    engine failed.
44. approximate-draws' close-call count, if the maintainer rules before S3 builds its header that dbarts.h reports it
    (that plan's Calls left open), is a field S3 adds, to `dbarts_results` if it is per run and to the info struct if it
    is the sampler's, never an entry of that plan's S2 that S3 then moves, so the header changes once. Alternative: an
    entry at its S2, two ABI events and an entry dec-B615's shape would retire. (2026-12-17) This is the rule, and the
    interaction with approximate-draws agrees with it: that plan adds no reader entry in either order. Its recommendation,
    its option (b), is per run, two per-chain arrays in `dbarts_results`; its option (c), two counts in the info struct,
    is the sampler's. S3 adds the field only if the maintainer has ruled it by S3's start (not ruled on 2026-12-17), as
    S3 ([Slices](#slices)) and the interaction say.
45. The names under dec-B639: the element `dbarts_forest_info`, as `dbarts_sampler_info` reports what `dbarts_sampler_spec`
    states and `dbarts_forest_info` what the sketched `dbarts_forest_spec` states; the parent's `forests` and `forestStride`,
    the sketch's own names; `forestsLength` for the elements the caller's array holds, since `numForests` is the sampler's
    count the library writes; `DBARTS_FOREST_INFO_INIT`. Its one 1.0 field is `numTrees`, `dbarts_forest_spec`'s first
    field's name and type. Alternatives: `dbarts_forest_facts`, which breaks the spec-info pairing; `numForestsGiven` for the
    length, a second "numForests" a reader must tell from the library's.
46. The caller's fields follow `structSize` in the sketch's order, `forestsLength`, `forestStride`, `forests`, then the
    library's fields as call 41 has them. Alternative: the pointer first, as the earlier tree-count buffer was, which orders
    the same three facts differently in the two structs.
47. `DBARTS_SAMPLER_INFO_INIT` sets `forestStride` to `sizeof(dbarts_forest_info)` as the caller compiles it;
    `dbarts_sampler_info_init` leaves it 0, since a library cannot know the element size a binding compiled, and a binding
    that forgets it is refused, never overrun. Alternatives: neither sets it, one more line for every C caller; or the
    function writes the library's element size, which on a library newer than the binding writes past each of the binding's
    elements.
48. No `dbarts_forest_info_init` function: every element default is 0 and a binding zeroes its memory, while the sketched
    `dbarts_forest_spec_init` exists for the creation element's nonzero defaults (base, power). Alternative: the function
    for symmetry, an entry and a hash event whose body is a memset.
49. The library writes each element field by `memcpy` at its offset and takes any stride at least the first release's
    element size; the stride is checked only where an element would be written (`forests` non-NULL and `forestsLength`
    above 0), so a caller that wants no forest leaves all three at 0. Alternatives: refuse a stride that is not a multiple
    of the element's alignment, a refusal no compiled caller meets; check the stride always, which refuses the function
    path's zeroed struct with no array.

50. (2026-12-13) A refusal is thrown, a `Refusal` exception carrying its status and today's text, to the guards dec-A426 and
    dec-B787 put on every R entry, every `unwindProtect` body and every flat entry, which raise it under R and return it as a
    status from a flat entry; no call site changes. Alternative: the sixth amendment's values, `[[nodiscard]]` at each of
    the 136 named lines and a `raiseRefusal` at each R site, chosen when nothing caught an exception at those boundaries;
    about 400 more lines and 5.5 more hours, and a second way of reporting a failure beside the engine's. The cost of this
    one: the catch sites that act between failure and raise are audited for context prefixes and `PutRNGstate`
    ([Refusals inside the shared code](#refusals-inside-the-shared-code)), with a seed pin per creation route.
51. (2026-12-13) The flat guard becomes each exported entry, generated from `DBARTS_C_API_LIST` over an internal body, so a
    program linking the standalone build is guarded as R's registration is; an R jump crosses it as call 60's
    `PendingJump`. Alternatives: the registration guard for R and a second wrapper set for the standalone build, two homes
    for one conversion; or no guard standalone, letting an exception reach a C caller's frames, which C cannot catch.
    (Revised after the seventh critique, finding 1: the sixth amendment's text left the R jump to "no catch", which an
    R-free file cannot give.)
52. (2026-12-13, revised after the seventh critique, finding 2; for the maintainer, a C caller sees it) During a run
    `dbarts_sampler_getInfo` answers from a snapshot the run takes on the calling thread before its workers start, so a hook
    reads the facts as the run began, `numSavedSamples` included; the live facts read chain 0's k, which its worker writes
    each sweep. Alternatives: (a) getInfo refused during a run like the rest, which leaves dec-B902's "reads of facts fixed
    for the run succeed" with no entry to apply to; (b) a reader that never touches chain state, with `kIsSampled` cached
    by every setter that can change it, a second copy of a fact to keep in step; (c) `numSavedSamples` moved to an entry
    of its own, against dec-B615's one struct holding every count. The sixth draft's holder record of the count is dropped:
    the store's count moves only after the join. Ratified 2026-12-13 (dec-A564, "(a)"), with the header sentence "During
    a run, numSavedSamples counts the draws stored before the run; the run's draws are counted once it returns."
    ([During a run](#during-a-run)).
53. (2026-12-13; for the maintainer) A sweep that leaves values not finite returns a status of its own, `DBARTS_NOT_FINITE`
    (-7, "a sweep left values that are not finite"; words revised by call 64, ruled), so a binding can raise its own error class as R raises
    `dbartsNonFiniteSweepError`; `DBARTS_R_CHECK` raises that class from the fields the thread's record keeps.
    Alternative: FAILED with an R-only note in the record, a binding telling it apart from other failures only by text.
54. (2026-12-13; for the maintainer) The sweep hook and the draw callback share STOPPED and CALLBACK_FAILED, whose words
    become "stopped by a callback" and "a callback failed", the message naming which callback and chain; the stop record
    holds which. Alternatives: statuses of the hook's own (two more codes for one sign rule); or the sixth amendment's words
    naming the draw callback, wrong when the hook stopped the run.
55. (2026-12-13; for the maintainer, a type a C caller compiles against) The chain view's operations return `dbarts_status`,
    as call 16 types every status entry. Alternative: keep `int`, as threaded-chains left them; source-compatible either
    way, and the token moves in S3 regardless.
56. (2026-12-13; for the maintainer, text an R user of stan4bart reads) A message that says a call was wrong keeps its
    entry's name and quotes the caller's values as passed (R7); a message that reports how a run ended names no entry and
    counts chains and sweeps from 1, as non-finite-sweep-check's sentence does, under dec-B920 and dec-B931. Alternatives:
    the entry's name and 0-based chains on every message, as the sixth amendment had it and today's flat run does (an R
    user of stan4bart reading "dbarts_sampler_run: ... chain 0"); or no entry name anywhere, which leaves a C programmer to
    find which of several calls failed. This amends error-style.md's R7, which has every flat entry's message name the
    entry; S3 records the amendment there. A refused index stays quoted as passed, from 0. Ratified 2026-12-13 (dec-A564,
    "(a) but keep the message simple"): the header states the rule in one sentence, "Run-end messages count chains and
    sweeps from 1; indices count from 0.", in place of the seventh critique's longer advice that a caller converting
    indices for its users validates them itself (call 66).
57. (2026-12-13) S3 calls the sweep hook through the build's callback unit, under `R_UnwindProtect` on an inline run as
    the draw callback is, closing the sweep-hook arm of board item capi-unwind-protect: an R error out of a hook unwinds
    to the entry instead of leaving the run in flight for good. Alternative: leave it to that item, a second change to the
    unit S3 writes; the cost here is one setjmp per inline sweep with a hook registered, about 20 lines and a test.
58. (2026-12-13; for the maintainer) `dbarts_sampler_destroy` returns a status, as dec-B902's "every flat C API entry that
    takes a sampler" reads: OK, a NULL handle included, and INVALID_ARGUMENT during the sampler's run (today it does
    nothing and the run raises). Alternative: keep it void, as `free` is, exempting it from the ruling; a destroy during
    a run then does nothing silently.
59. (2026-12-13) No facts field for what the chain view or the sweep hook can do (a chain's own offset, the shared level
    move): a caller learns it from setSweepHook's UNSUPPORTED and the view's statuses, as stan4bart does. Alternative:
    fields such as `takesChainOffset`, two more facts for capabilities a probe answers once at setup.

60. (2026-12-13, the seventh critique's finding 1) An R jump crosses the R-free guard as `bartcore_host::PendingJump`, an
    opaque exception holding a `void*` token that only the R build's callback unit throws; the guard catches it first and,
    after its try block closes, calls the build unit's `resumeJump`, which is `R_ContinueUnwind` under R and an abort in the
    standalone build, which never throws it. The run's warnings are emitted after the try block too. Alternative: keep an R
    registration wrapper whose only job is the resume, a second layer around each entry under R and an `UnwindJump` that
    still crosses the exported symbol's frame as a C++ exception.
61. (2026-12-13, finding 9) The guard reads each entry's kind (VALUE, STATUS, SAMPLER, RUN_READ, NULL_OK) from a trait in
    the flat file, `entryKind<Name>`, the primary template undefined so a new entry without a kind fails the build.
    Alternative: a fifth column in `DBARTS_C_API_LIST`, visible in the shipped header and to every consumer's stub
    generation for a fact only the library reads.
62. (2026-12-13, finding 5) stan4bart's logistic-family S0, a dbarts engine slice (the shared level move admits a logistic
    response; two header sentences on the chain view; tests/cpp, test-capi.R's consumer and level-shift-exact.R's logistic
    arms in exact-gates), lands after non-finite-sweep-check and before S2a. Alternative: after S3, at about the same rebase
    cost, which holds stan4bart's family work back behind this plan.
63. (2026-12-13, finding 4) S2b's `createSamplerOrRaise` raises a `Refusal` bare, without "sampler creation failed: ", and
    S2b shows each build-stage refusal unreachable from R (the R parse refuses first, each with its pin) or runs it before
    `createChainRngs`, so a refusal neither carries the prefix nor follows a `PutRNGstate` that wrote draws. Alternative: keep
    the prefix on a build-stage refusal reached from R, the words then depending on the route.

64. (2026-12-17; ruled (a) by the maintainer, dec-B959, 2026-12-17) dec-B949 sends a linear leaf set by rounding through
    the same stop as a value not finite (`NonFiniteSweep`, quantity `linearLeaves`; R raises one class,
    `dbartsNonFiniteSweepError`), so call 53's status covers a case its first words did not describe. Ruled: keep the
    status, `DBARTS_NOT_FINITE`, and widen its fixed words to "a sweep left values that are not finite or not
    accurate". The alternatives shown were keeping call 53's words, renaming the enumerator, and a status of its own.
    The message, the engine's sentence, names the cause either way ("k is too small for the linear leaves to be
    computed accurately"). `DBARTS_STATUS_TEXT` stringizes each status's name, value and words and `dbarts_apiToken`
    folds them, so S3 bakes these words into the token. R users never read these words: R raises from the engine's
    sentence.
65. (2026-12-17) S2a does not wait for approximate-draws' merge; whichever feature merges second rebases over the
    other, and the plan states each order's work (calls 14, 35 and 44, S3). approximate-draws merges once, at its end
    (dec-B494, its call 6), and on 2026-12-17 has S2's last part, S3, S4 and S5 left (about 29 planned hours and their
    reviews). Alternative: the sixth amendment's window, S2a after that merge, which states one order only but holds this
    plan behind that feature's last three slices for a saving of about 2 hours (S5's append and routing).
66. (2026-12-17) The header carries call 56's ratified sentence alone on counting; the seventh critique's longer advice
    (a caller converting indices for its users validates them itself) is not added, as the maintainer asked the message
    kept simple. Alternative: both sentences.
67. (2026-12-17) dbartsControl(rescaleTrees = ) (dec-B952, landed with dec-A576) is a move setting read at creation
    (`SamplerOptions::rescaleTrees`), so S2b carries it in the extension's move group, which dec-B575 leaves for an
    append, as a field whose 0 means the step on, the default, as invariants 1 to 3 ask. Alternative: a 1.0 field, the
    one move setting shipped ahead of its group. The field's public name, read so that 0 means on, is the append's to
    choose.
68. (2026-12-17, the eighth critique's finding 6) Call 52's ratified sentence stands once, in the comment of
    `dbarts_sampler_info`'s `numSavedSamples`, and the DURING A RUN paragraph points to it, as the close-out's check
    (scratch/close-out-2026-12-13/check/C47.md) drafted it beside the field; a reader of the field meets it there.
    Alternative: the sentence in DURING A RUN and a pointer from the field's comment, which a reader of the struct alone
    misses. Either way the ratified words stay one sentence, unchanged.
69. (2026-12-17, the eighth critique's finding 3c) If the close-call field is ruled, its arrays are `double*`, one value
    per chain, as every other `dbarts_results` array but `varcount` is; a count is exact in a double to 2^53. Alternative:
    `int64_t*`, the engine's own type, a second element type a binding must handle for one field. The type is frozen at
    1.0-0, so approximate-draws' message on the field states it.
70. (2026-12-19, S2a, the coordinator's call) A `Refusal` passes the flat guard with its own text: `captureExceptions`
    marks it on `CapturedError`, as it marks the non-finite sweep, and `callRaisingExceptions` adds the entry's name to
    every other exception only. Thrown under the label, "dbarts_sampler_setOffset: offset contains non-finite values"
    named its entry twice and the shared texts that name none (a sparse leaf covariate's, for one) gained a name, so every
    refusal a flat entry raises would have changed. Alternatives: drop the name from the validators' text and let the
    guards add it, which changes R's words, the .Call guard having no label to add; or leave the flat validators on
    `Rf_error` until S3, which keeps the shared code on R and undoes the split this slice makes.
71. (2026-12-19, S2a, revised after its engine review) No counter of the bodies `unwindProtect` holds. Mutant 6 crashes R
    on arm64 macOS and on x86 Linux as it raises the refusal, so the crash is the sign and a counter is never read.
    Alternative: the counter, a hook in every build for a platform whose R frames let an exception through silently, of
    which none was found.
72. (2026-12-19, S2a) `translateSource` publishes a CSC triple as it was given, with no `columns` argument, since no caller
    asks for a subset; the flat wrapper drops a triple no column names, so an old caller's unused pointers reach the engine
    as before. Alternative: the stage drops it, which would hide a sparse part from the R parse's own checks.
73. (2026-12-19, S2a) The level-count ceiling check runs before a sparse factor's reference codes are resolved, so "supports
    at most" stays the text a user meets. One input reads differently, a container written by hand that declares more
    than 65535 levels and a reference code past 65535: the 16-bit code wrapped round, so the container was accepted under
    another reference or refused as holding no existing code, and the stage now refuses it as past the limit. Every route
    that builds a container matches its levels to the sampler's first. Alternative: keep the wrap.
    test-sparse-factor.R pins the text a user meets, "a categorical predictor supports at most 65535 levels".
74. (2026-12-19, S2a) A multi-forest, pinned-sigma, undefined-test-fit or fixed-weight refusal is UNSUPPORTED, the sampler
    never able to do it; every other shared refusal is INVALID_ARGUMENT. No route reads the status before S3. Alternative:
    leave the split to S3, with every validator's status then revisited.
75. (2026-12-19, S2a's engine review) A test frame of no rows with a dense factor beside a sparse numeric column is taken,
    as every other frame of no rows is, by `$setTestPredictor`, `$setTestPredictorAndOffset` and creation's `test`; the
    next run has no test fits. Main's creation took it too; its two setters refused that one shape with "a leaf covariate
    column cannot be a sparse test column", wrongly, the sampler having no leaf covariate. Pinned in
    test-sparse-factor-frames.R. Alternative: restore main's refusal.
76. (2026-12-19, S2b) `x` and `xTest` are pointers to `dbarts_predictor_source` in the spec, where the header diff embeds
    the struct: a struct inside another cannot grow, and the source grows by its own `structSize`. Alternative: embed it and
    freeze its size at 1.0-0.
77. (S2b) `namedSd` is 0 for none, so every field of the spec and the extension reads zero as absent. Alternative: NaN, the
    engine's spelling, which an all-zero description could not say.
78. (S2b) Creation is two halves. `SamplerBuild::prepare` checks and translates and draws nothing; `finish` reads the
    seeds and builds. The R parse draws its chains' seeds between them, so no refusal by `prepare` moves R's stream;
    those in `finish`, which only the engine can tell, come after the seeds, as on main. `buildSampler` is the two
    together for a caller whose seeds the spec holds. Alternative: one call, the seeds drawn ahead of it, under which a
    refusal moves the stream that base leaves alone.
79. (S2b) A size in a refusal is printed with `%lu` and a cast, as every other message of the bridge is. Alternative: the
    `gnu_printf` attribute under MinGW, one change that lets S3's messages keep `%zu`, at the price of a second macro for
    one compiler and two spellings in the bridge. S3's messages take the cast too.
80. (S2b) The build refuses every value the engine could not run: what the R parse refuses first (its words stand, the
    build's reach a C caller) and six that only a hand-written slot brings from R, each taken by main: an offset
    or a gaussian or aft response that is not finite (the other families' keeps its family's words), `n.thin` 0 (main returned garbage), an infinite `leaf.scale`, a missing test value in a
    column that had none in training, and a `sparseDensityThreshold` above 1 (main ran it as 1). R's parse does not
    catch the last, though it states the bound: `assertDoubleConstraint` in src/rc/bounds.c holds RC_LEQ on a double
    only where the bound is infinite, a fault older than this slice. A control with a slot set by hand reaches the
    build through `xbart(control = )`, which call 89 closes; `$setControl` refuses an `n.thin` of 0 itself (dec-B983), so
    the parse's words come first there and at a creation, and the build's reach a C caller.
    An infinite test offset and an infinite or zero sigma prior scale pass, since a public call reaches them and main
    takes them. Alternative: check these in the C entry alone, two lists to keep equal. (The C entry refused an infinite
    test offset until dec-A673, and now takes it too.)
81. (S2b) Where two things are wrong with hand-written objects, the one named can differ from main's, the fill reading the
    objects before the build checks their values. Alternative: none that keeps the checks in one place.
82. (S2b) A several-forest record's `sd` or `amplitude.df` of 0, which only a hand-written record holds, is refused by the
    parse in the engine's words, since 0 means absent in a `ForestRecord`. Alternative: a flag beside each.
83. (S2b) The parse keeps the block counts' sums, the variance calibration and the mixture's sum in R's words, ahead of the
    fill; the build repeats the first two in its own. The mixture's sum is the parse's alone, the extension being internal
    until a header append ships it, whose slice adds the check.
84. (S2b) A family without a residual scale is handed FREQUENCY from R whatever its model slot says, so the build's refusal
    of PRECISION there is a C caller's. Alternative: pass the slot through, which a hand-written one would then trip on.
85. (S2b) Texts that name no entry today stay bare in the build, and every new one leads with the caller's label, "sampler
    creation" from R. S3's entry must therefore name itself to a Refusal that does not. Alternative: label all of them,
    which changes R's words.
86. (S2b) "could not allocate rng" keeps its text with INVALID_ARGUMENT, there being no better status in the header yet; S3's
    OUT_OF_MEMORY takes it.
87. (S2b) xbart's folds size the weights and offset buffers as every creation does, n doubles more each and no draw moved.
    Alternative: an exception in the one adopter for a holder no setter reaches.
88. (S2b) A fold still ignores a variance record and several-forest records, and a multinomial creation a variance record,
    as main does: the R surface refuses both. Alternative: refuse them in the build, which no caller can reach.
89. (S2b, after review) `xbart` checks its control's validity once its own settings are on it, as `dbarts`, `bart` and
    `dbartsSpec` do, in the plain words `bart` gives, so a slot set by hand is refused in R's words. It refuses a hand-set
    `storage` other than the two as well, which ran as "double". Alternatives: the bare `validObject`, as `dbarts` calls
    it, whose message leads with the class; or the build taking a threshold above 1.
90. (S2b, after review) The build holds `splitProbabilities` to a sum of 1 at the R parse's tolerance, in one constant, which
    refuses all-zero and infinite ones too. Two calls no public route makes now refuse where main ran: a fold over some of
    the columns with split probabilities, for which main read the first columns' whatever columns were chosen, and a
    hand-written NaN. Alternative: the header says the engine divides by the sum at each node, which leaves all-zero and
    infinite ones to fail there.
91. (S2b, after review) The build refuses a `LeafRecord.model` outside the list, MONOTONE without directions and CONSTANT with
    them. Directions beside LINEAR or GP stay the factory's refusal, whose text R shows, and all-zero ones there pass, as on
    main. Alternative: refuse those in the build too, which changes R's words. Left for the append that ships the leaf
    fields, the 1.0-0 spec having none: LINEAR or GP without covariates runs as CONSTANT, and covariates beside CONSTANT or
    MONOTONE and lengthscales beside LINEAR are dropped, each silently. That append refuses all three.
92. (S2b, after review) The fields of `ForestRecord` and `MultinomialRecord`, the shares, basis scales, anchor and unit are
    read off the built sampler, whose draws the tests compare with those of the engine's factory handed the same values.
    Alternative: accessors on `SamplerBuild` for the two engine specs, which only a test would call.

## Open calls

The eight calls the 2026-12-13 amendment took by recommendation (51 to 58) were settled at that day's close-out
(dec-A564; [Ruled](#ruled), 15): the maintainer was shown calls 52 and 56 and ratified both, each with a header sentence;
calls 51, 53, 54, 55, 57 and 58 were kept because neither review lens flagged them (dec-B871), and he did not see them.
Calls 60 to 63 are internal or ordering. Call 64, the fixed words of NOT_FINITE now that a linear leaf set by rounding
takes that stop (dec-B949), was ruled on 2026-12-17 (dec-B959): the status keeps its name and its words are "a sweep left
values that are not finite or not accurate". It changes nothing an R user of dbarts or stan4bart reads (R raises the
classed error from the engine's sentence). No call of this plan is open.

One question is approximate-draws' and is put to him by that plan: whether dbarts.h reports the close-call count (its Calls
left open; recommended there, two per-chain arrays in `dbarts_results`). It is not ruled on 2026-12-17. If he rules it
before S3 starts, S3 adds the field (Calls made, 44); if later, it is an append to a size-led struct that no consumer
rebuilds for, which re-bakes the token and, after 1.0-0, bumps the minor version (S3). Open call 8, the last of the
earlier rounds, was ruled on 2026-11-07 as (d) (dec-B639; [Ruled](#ruled), 9).

## Slices

### S1 (its own feature): build-time math and printing - LANDED

Landed on main 2026-11-03, cbed014fb to 789ad3ff1, recorded in d6ef1cc13 (dec-A260); built as
[Build-time math, printing and interrupts (S1, landed; S3 for the poll)](#build-time-math-printing-and-interrupts-s1-landed-s3-for-the-poll)
says, with the review's fix round (the `standalone-config` check, the standalone driver's flag checks, prefix.h's note on
cospi, the README's warnings and license lines) and the orchestrator's configure fix. Gates as dec-A260 records them: tests/cpp
426 ok, plain and under ASan and UBSan, on the reference build and on x86; the grid bitwise per routine on both; the
standalone target from a clean archive referencing nothing of R; tinytest; the trio bitwise on the reference build; the four
snapshot files; R CMD check --as-cran, no standalone/ file in the tarball; CI. Lines: about 910 written, 6,329 copied, 395 of
reduced headers, against ~350, ~6,000 and ~400 planned. The review ran mutants 1 to 4 ([Mutants](#mutants)).

What S2a starts from: the engine and the support library call R only through the six ext_ names and io.h's two print macros,
and randomBase.c's R generators compile under R only; standalone/ holds the copy, io_standalone.c and the checked-in
configuration headers; tests/cpp builds misc, external and the copy standalone but nothing above them. Still on R, for S2a to
S3: the shared refusals' `Rf_error`, the flat file's `R_alloc` and `R_finite`, the poll, the callback leaf and the slow-count
warning in the bridge's core, and `predictPartition`'s main-thread rule. No host_r.cpp or host_standalone.cpp exists yet (S3).

### S2a: thrown refusals, one translate stage (bridge)

Steps (revised 2026-12-13, Calls made, 50): `Refusal`, an exception carrying a status and today's text; the twenty-two shared
validators declared in R_interface_bartcore_common.hpp at 0db6eb9cb, `refuseCountOverCap` among them (Calls made, 36), and
the flat file's `translateSource`, `validateTestSource` and `refuseTestMissingness`, throwing it where they call `Rf_error`;
no call site changes (the validators' names stand on 114 non-comment bridge lines and 22 flat ones at 0db6eb9cb; the
implementer recounts on S2a's base, by one rule, into the recount table of [Refusals inside the shared
code](#refusals-inside-the-shared-code): each validator call site, its enclosing guard and any catch site or bracket between,
the seventh critique having found none at 0db6eb9cb). R_interface_bartcore_common.hpp split into the R-free core and the SEXP-facing half; `translateSource` moved into
the core, used by the R parse's views and the data handle,
carrying the engine's per-column channels (the shipped field waits for S3); the creation routes' catch (the shape
`createSamplerOrRaise` has) left as it is in S2a, no validator running under it; S2b changes it (Calls made, 63). What it takes as it stands: forest-door's and coefficient-prior-live's live forest entries
(`bartcore_setForestSd`, `bartcore_setForestCoefficient`, `bartcore_setForestTreePrior`), which call no shared refusal and keep
their R-only `Rf_error`s; frequency weights' lifted and widened refusals (`enforceBinaryWeightPolicy` taking 0/1 on probit and
ordinal and a logistic 0, `refuseCountOverCap`'s product cap, `validateResponseSupport` taking successes up to the trials),
converted as that feature leaves them; latents-first's setState without its digest and zero-weight reconciliation, which
holds no shared refusal. The fourth review's bridge code, none of it a shared refusal, keeps its R-only `Rf_error`s and moves
to the SEXP-facing half as it stands: S-D's `refuseVarianceCalibration` and parseModel's infinite-df refusal (raised in the
R parse before the spec fill), S-A's sweep-closure checks (`checkSweepBuffer` and the shape stop in
`bartcore_runWithCallback`, an R entry, not a flat one) and the warm-start value refusal, S-C's
`bartcore_sampleHyperparametersFromPrior` (landed, dec-A269: its captured engine refusal and attempt-count refusal, raised
after every C++ object of its frame is gone, and its poll), and S-B's setCutPoints floor and repeated-cut refusal (landed,
dec-A270). The work landing before S2a, each taken as it stands: rchk-findings' protection of the model's slot reads
(PROTECT and UNPROTECT around `slotOrNull` in parseModel, parseDartSettings, the move-record readers, the variance and
forest record readers, `refuseVarianceCalibration` and `forestMessageName`), which S2a's wrapping must keep balanced where a
wrapped call sits between them; frequency weights' binomial setData (dec-B628) and nbinom's counts reading under every
creation (dec-B632, the bridge's creation-time switch removed), R-only entries and no shared refusal; state-basis-levels'
`bartcore_setState` argument and glue reorder (dec-B647), moved to the SEXP-facing half as it stands, wherever its builder
puts the level record (its plan has an R attribute; the engine's state, its alternative, holds no shared refusal either);
multinomial-setdata's setData (landed, dec-A541), which lets a multinomial sampler past `refuseMultiForestMutation` at
setData while BCF stays refused and replaces the counts and trials the holder owns, which the softmax combiner borrows;
threaded-chains' chain offsets and `refuseChainOffsetRederivation`, level-shift-capi's shared move and dec-A426's
`refuseSwappedResponse`, gp-leaf-k-zero's and k-infinite-draw's engine checks (no shared refusal), each taken as landed;
non-finite-sweep-check's `CapturedError` fields and classed raise, which S2a leaves where that slice puts them (S3 moves the
flat run's to a status). sampler-core-and-family-records' SC1 to SC3 come after S2b (dec-B1006).

Gates: tests/cpp, every target; the full tinytest suite in one process, every message pin unchanged (frequency weights' and
hurdle-completion's new pins among them); the recount table, every row with no catch site or bracket between the call and
its guard; the trio bitwise; the four snapshots on the reference build; R CMD check --as-cran
from a clean tarball, no standalone/ file in it; sanitizers on tests/cpp and the R-loaded ASan run over the creation and
mutation suites; mutation-battery verify-anchors; rchk dispatched on the branch tip, no finding (main's are zero once
rchk-findings lands); the x86 leg.

Budget (2026-12-13, after the seventh critique): ~520 lines (the throw replaces the wrapping; the split and the move are as
before; the recount table in place of about 80 lines of pins). Agent ~8.5, review ~4.5, gates ~3.5: ~16.5 hours.

As built (2026-12-19, on main 965322459). The R-free core is bridge_core.hpp with bridge_core.cpp, beside refusal.hpp's
[`Refusal`](../../src/refusal.hpp): the holder, its registered hooks, the twenty-two validators, the checks a predictor view
meets and the one `translateSource`, which turns a [`PredictorDescription`](../../src/bridge_core.hpp) (the shipped source's
fields plus `denseChannels`) into the engine's view. tests/cpp compiles both with no R include path
(`bridge-core-standalone`) and runs them as the suite "bridge_core". The flat file keeps a wrapper that reads the
shipped struct and owns what a transient R allocation held; the R parse of creation, setData, test data and mixed or
sparse replacement predictors fills a description. A plain numeric matrix handed to predict or to a setter has one block
and nothing declared, so it keeps `densePredictorSource`. `translateSource` checks no row count: every S2a caller takes
the count from the source, as the 1.0 spec does, which carries no other; an entry of S3's that gains a count of its own
adds the check. dbarts.h is untouched. Calls made 70 to 75.

### S2b: the plain-C specification (bridge)

Steps: src/spec_internal.h with `dbarts_sampler_spec`, its INIT and `dbarts_weights_type`, which S3 moves to dbarts.h, and
`SpecExtension`; src/sampler_build.cpp with `buildSampler`, taking over the engine-building half of createHolder,
optionsFromParsed, the two multinomial routes and createFromHandle; the R parse filling spec and extension (the parse functions
keep reading SEXPs; their outputs become spec fields); seeds through `hasSeed`/`seed` or `chainSeeds`; the weights reading,
frequency weights' resolved model slot becoming `weightsType` and its resolution table the build's check; frequency weights'
binomial counts slot under logistic becoming `y` (the successes) and `trials`; a tests/cpp suite that fills every spec field
with a distinct value and checks the engine options built from it field by field, so a field the build forgets fails by name
(`weightsType` and `trials` among them); the extension's public-shaped part (`ForestRecord`, `MultinomialRecord` and the
one-forest groups 1.0 leaves out, with approximate-draws' method and tolerance if that feature merged first, Calls
made 35, and rescaleTrees in the move group, Calls made 67) laid out as the sketched append, the several-forest and multinomial R routes reading it; the 1.0 reading rules (zero tail, reserved
families, fields read only under the families that name them, `trials` off LOGISTIC refused). The forest records are as on
main: coefficient-prior-live writes `held.amplitude`, `amplitude.df`, `sd` and `share` at its live door and adds no slot, so
`ForestRecord` mirrors forest-door's records. The build stage repeats S-D's variance calibration in its own words over the
extension's variance group (Refusals), R's words staying in the parse before the fill. What it takes as it stands, all
landed: S-G's starting sigma regressed on each forest's basis (dec-A267), which R resolves and the spec's `sigmaEstimate`
carries; S-B's cut-grid floor (dec-A270), which `cutGridIsValid` holds in the engine, so the R-only cut-grid record the
extension carries needs no check of its own; S-C's hyperparameter draw (dec-A269), no creation route and no creation field,
whose exact-prior tests in test-prior-predictive.R read k's prior, DART's six and the response hyperpriors off a created
sampler, so a prior field the build forgets moves them. And as they land before it: rchk-findings' protected parse, which
the rework keeps balanced as its outputs move into spec fields (its own gate, rchk on the branch tip, catches a slip);
nbinom's counts reading under every creation (dec-B632), so under NBINOM every pair the weights check accepts reads
`weights` as counts, 0/1 weights included, with no creation record for it; multinomial-setdata's setData (dec-A541,
landed), which replaces the holder's counts and trials after creation, so `MultinomialRecord` borrows them from the holder as the combiner does today, never a
copy taken at the fill.

Gates: as S2a, plus a binomial and a frequency-weighted sampler created through the spec against the same fits created on the
base, bitwise, and, if approximate-draws merged first, a fit under each of its methods likewise; a fit with
`rescaleTrees = FALSE` likewise; a multinomial sampler created through the spec,
then given `$setData` at another row count (dec-B640), against the same calls on the base; a fit with threaded chains and
a sweep hook, and one with a shared level move, created through the spec against the base. The 2026-12-13 amendment changes
nothing else in S2b: no landing since the sixth amendment touched the creation routes' fields but the chain count's reading
of `numThreads`, which threaded-chains left in the control the spec copies.

Added after the seventh critique (finding 4; Calls made, 63): `createSamplerOrRaise` raises a `Refusal` with its own text,
without "sampler creation failed: ", and a creation route's `PutRNGstate` is not reached by one; the implementer lists each
build-stage refusal (the variance calibration in its own words, the weights table, the 1.0 reading rules, the engine's
creation refusals) with the R parse's refusal that reaches the same input first and its pin, and any it cannot show
unreachable from R runs before `createChainRngs`, its words pinned through R. Gate: that list in the report; for any
refusal reached from R, `set.seed(1)`, the refused call, then `runif(1)` against the base build.

As built (2026-12-19): [`SpecExtension`](../../src/spec_extension.hpp), [`SamplerBuild`](../../src/sampler_build.hpp) with
[`buildSampler`](../../src/sampler_build.hpp), and the parse's
[`fillSpecification`](../../src/R_interface_bartcore.cpp), which the four creation routes share; the data handle builds its
store through [`buildStore`](../../src/sampler_build.hpp). Calls made, 76 to 88.

Budget: ~1,830 lines (header ~220, extension ~300, build stage ~720 moved, parse rework ~430, tests/cpp ~290, the bare
refusal and its list ~40). Agent ~21, review ~7.5, gates ~5: ~33.5 hours.

### S3: statuses, the creation entry, the sigma getter, the facts struct, the header (bridge, flat entry file, tests)

Steps: `DBARTS_STATUS_LIST` with its words and `dbarts_statusString`; the list as in [The header diff](#the-header-diff);
`dbarts_sampler_create`, `spec_init`, `getSigmas`, `lastErrorMessage` with the overwrite-on-every-failure record;
`dbarts_sampler_info`, its INIT, `info_init` and `getInfo` (dec-B615), with `dbarts_forest_info`, its INIT and the stride
rule (dec-B639), the eleven one-fact entries and their provider-side bindings removed, `std::logic_error` mapped (Calls
made, 43); C_interface.cpp
off R (owned scratch, statuses, the thread's record); `predictPartition` thread_local; predict's join keeping its category;
src/host_r.cpp and standalone/host_standalone.cpp, with the callback catch for the inline call and the worker trampoline; the
engine's three-way stop record (continue, stop, failure with chain and value or text) in place of the one stop flag, and the
lowest-failing-chain rule; the holder's origin and destroy; `dbarts_R_raiseStatus` and `DBARTS_R_CHECK` (dec-B578), forwarding
only neutral text; `denseChannels` in the shipped source; the hash folder and both tokens; the header's prose, the callback
contract rewritten, carrying latents-first's sentences for `dbarts_sampler_getLatents` (what it returns after a run and
between a setter and the next run) and for a stop inside the latent draws, which then open a sweep, into the status form,
and frequency weights' sentence on a frequency row's latent; the spec's block stating `weightsType` and `trials`; the info
struct's block ([The sampler's facts (dec-B615)](#the-samplers-facts-dec-b615)). The stop record sits where latents-first leaves the
sweep: the callback still fires at the record, the sweep's last step, and the interrupt's cancel point inside the latent draws
keeps its arm. In [`Sampler::run`](../../src/bartcore/sampler.hpp) it replaces the `stoppedByCallback` out-parameter and the
relay's `stopped` flag beside what S-A and S-B put there, both landed: S-A's stopped-run guard and `running_` flag, and S-B's
observer scratch (`provideObserverScratch`, one block per channel the fit carries, allocated in the run's frame only when a
callback is registered, from `Chain::carriedChannels`), with the per-draw strides `Results` gained for it (dec-B600,
dec-A270). The flat run keeps S-B's `results.k` rule (left NULL to the engine where `kIsSampled` is 0) under its status
return, and the poll moved to src/host_r.cpp serves its five call sites, S-C's among them (Context). Tests: consumer.c and test-capi.R rewritten for statuses
(each entry's failure reached and its status and message read; INIT plus data and seed against `dbarts()`'s draws bitwise; a
C-created sampler against the R-created one bitwise, a binomial one with `trials` and a gaussian one under FREQUENCY among
them; `denseChannels` with packed blocks against the dense source; getSigmas on two chains and its UNSUPPORTED on a
heteroscedastic sampler; `DBARTS_R_CHECK` raising an error, through the interrupt test hook an interrupt, and under
`setTimeLimit` the time limit's error, as test-monotone.R pins for R's run; `DBARTS_R_CHECK` on a failure whose message is
empty raising `dbarts_statusString`'s words; two samplers predicting on two threads; a C-created handle destroyed; and the four
callback paths, each run on a gaussian sampler of two chains: a positive return on chain 1 (STOPPED, no message, results
discarded, a second run valid from where it stopped), a negative return (CALLBACK_FAILED, the message naming the chain and the
value), a `std::runtime_error` thrown on a worker (two threads, CALLBACK_FAILED with its `what()`, the process alive), and the
same thrown inline (one thread, the same status and message); and, under R on an inline run, an `Rf_error` from the callback
still reaching R as its own error; a callback that calls `dbarts_sampler_run` on its own sampler getting INVALID_ARGUMENT
and the outer run completing), the five handshake arms kept, and S-B's recording callback with its channel arms over the
four routes kept under the status return; the facts struct, every accessor call in consumer.c (83 mentions in 1,778
lines at 0db6eb9cb) read from it through one helper: each field on gaussian, probit, Student-t, BCF, multinomial and variance-forest
samplers against R's view of the same sampler; the forest elements (dec-B639) on BCF and multinomial against R's tree
counts, each array placed between sentinel words: a short array (`forestsLength` 1 on BCF: forest 0 written, the next
slot's sentinel intact, `numForests` 2), a long array (`forestsLength` 4 on BCF: two written, slots 2 and 3 intact), a
larger stride than the library knows (`sizeof(dbarts_forest_info)` plus 16: each element at its offset, its tail intact),
and an older element size (the `spec-append` target's test field, below); `forests` NULL with the other fields written;
`forestsLength` 0 with a stride of 0 accepted; a stride of 0 and a stride of 4 with an array refused with their messages,
the struct and the array untouched; `dbarts_sampler_info_init`'s struct with an array and no stride refused, the INIT's
accepted; `usesVarianceForest` 1 on gaussian and aft with a
variance forest and 0 on gaussian, probit, multinomial and BCF, unchanged after `$setVarianceForest(power = 3)` and on the
re-read handle after `s$copy()` (critique amendment 1's arms, built here); `usesStudentResidual` equal to whether a run
writes a preset `results.residualDf`; S-B's `kIsSampled` transitions through setLeafPrior and setModel read from the struct;
a re-read after a run, setTreeStorage, R's setTestPredictor and a setData of another row count (a gaussian, a binomial
under dec-B628 and a multinomial under dec-B640's slice); a struct whose `structSize`
ends before its last field leaving a sentinel there; `structSize` 0 and below the first release's refused with their
messages; stan4bart-shaped reads (one forest, an array of one); a tests/cpp unit for `dbarts_statusString`, every listed status
against its words and an unlisted one against "unknown status"; tests/cpp's `standalone-consumer` target: a C99 file including the prototype
view, creating gaussian, probit and Student-t samplers, running, predicting, reading sigma, refusing, destroying, built and
linked with no R, `nm` showing no undefined R symbol, and its draws compared with the R-created sampler's at the same spec and
seed; the `spec-append` target of [Forward compatibility with several forests and multinomial](#forward-compatibility-with-several-forests-and-multinomial)
(the test-only append, the 1.0-sized and the appended consumer, the two-forest arm, the nonzero-tail refusal, and the
forest element's test field read at the 1.0 stride and at the appended one); the
cpp-tests workflow runs both. Docs: dbarts-embedding.Rd's C section, the architecture's layering and callbacks sections,
NEWS.

Added on 2026-12-13 (dec-B902, dec-B787, threaded-chains, non-finite-sweep-check): the guard generated as each exported entry
over an internal body, each entry's kind read from `entryKind<Name>` ([The guard](#the-guard), Calls made, 51, 61), its
during-run refusal with getInfo marked the one read, answering from the run's snapshot taken before the workers start
(Calls made, 52); `PendingJump` and `resumeJump` in the two build units, the guard catching the jump first and resuming
it, and emitting the run's warnings, after its try block (Calls made, 60); `destroy`, `setDrawCallback`, `setNumThreads` and
`setSweepHook` returning statuses (Calls made, 58); the chain view's operations typed `dbarts_status` (Calls made, 55);
the sweep hook called through the build's callback unit with the draw callback's catch and, inline under R,
`R_UnwindProtect` (Calls made, 54, 57); NOT_FINITE and the thread record's fields, `dbarts_R_raiseStatus` raising
`dbartsNonFiniteSweepError` through `stopNonFiniteSweep` and the k-divergence warning moved to the warning routing
(Calls made, 53); the messages' prefix and counting rule (Calls made, 56); the misuse record, its post-join raise on the
flat and R routes and `returnsStatus`'s table removed; the family-growth sentences (dec-B768). Tests added: each entry
called from a draw callback and from a sweep hook at one and two threads returning INVALID_ARGUMENT and changing nothing
(replacing test-capi.R's during-run arms that read the R error and tests/cpp's record pins); getInfo from a hook equal to
getInfo before the run, then the run's count after it; a hook returning 1, -1 and throwing, each status and message, the
process alive at two threads; under R an inline hook's `Rf_error` reaching R as its own error, a second run then
completing (capi-unwind-protect's arm); nfsc-plan's non-finite injection through the flat run returning NOT_FINITE with
its sentence, and through `DBARTS_R_CHECK` raising `dbartsNonFiniteSweepError` with the fields nfsc's tests read; the
chain view's three operations' statuses as threaded-chains pins them, under the new type; `dbarts_sampler_destroy(NULL)`
returning OK; getInfo from a hook at two threads with k sampled, under ThreadSanitizer (the snapshot); an inline draw
callback's `Rf_error` reaching R as its own error through the generated guard, and a run under `options(warn = 2)` whose
slow-count warning becomes an error with no leak under ASan (the jump and the warning after the try block). consumer.c
resolves every entry it will call during a run on the main thread before the during-run arms, as the header's stub rule
asks (the seventh critique's finding 8).

The in-tree consumers outside consumer.c (the seventh critique's finding 3): benchmarks/R/level-shift-exact.R's compiled
consumer (its `setSweepHook(...) != 1` test becomes `!= DBARTS_OK`, and its other calls take statuses) and
inst/tinytest/capi/throwing.cpp (its `dbarts_sampler_numChains` read from getInfo, its calls taking statuses), under 40
lines; S3's implementer recounts with `grep -rln dbarts_sampler_ benchmarks inst tests` on S3's base (at 0db6eb9cb:
level-shift-exact.R, test-capi.R, consumer.c, throwing.cpp, tests/cpp/test_capi.cpp, and a comment in test-aft.R).
Docs, added: error-style.md's R7 amended for the run-failure messages (Calls made, 56).

Added on 2026-12-17: the two ratified header sentences, word for word, call 52's in the `numSavedSamples` field's
comment with DURING A RUN pointing to it (Calls made, 68) and call 56's in `dbarts_lastErrorMessage`'s block (dec-A564;
[During a run](#during-a-run), [Statuses](#statuses)), pinned by a tinytest arm in test-capi.R that reads the installed
header (`system.file("include", "dbarts", "dbarts.h", package = "dbarts")`), joins its `///` comment lines with single
spaces and finds each sentence once with `grepl(..., fixed = TRUE)` (about 10 lines); NOT_FINITE's words as Calls made 64
leaves them once the maintainer rules; and test-capi.R's non-finite arm gaining the linear leaves' stop (dec-B949; the 1.0
spec creates constant leaves only), its flat run returning NOT_FINITE with the engine's sentence and `DBARTS_R_CHECK`
raising `dbartsNonFiniteSweepError`. Its fixture is an R-created `dbarts()` sampler, not `bart()`'s route: a logistic
response with an offset of 1e14 on every row and `linear()` leaves on a column of two values, which stopped at sweep 13
in the critique's run and at sweep 28 in the amendment's (seed 1, 200 rows; main 26fef62a9, shipped mode), with "k is too
small for the linear leaves to be computed accurately". A fixed k of 1e-20 does not serve: test-linear-leaves.R reaches
the stop through `bart()`, whose chains start from trees drawn from the prior (dec-B955), while a `dbarts()` sampler starts
from single-leaf trees and ran 40 sweeps at that k without stopping (the critique's run). For approximate-draws, by which
feature merges first (Calls made, 14, 44 and 65):

- If approximate-draws merged first: S3 moves its flat close-call warning (src/C_interface.cpp's
  `raiseCloseCallWarning`, the holder's `closeCallsWarned`) to the warning routing with the slow-count and k-divergence
  warnings, emitted after the guard's try block, its flat-route test kept (about 15 lines, a quarter hour). If the
  maintainer has ruled the close-call field by S3's start, S3 adds it (to `dbarts_results` under that plan's
  recommended option, to the info struct under its other; Calls made, 44 and 69), with its hash fold and an arm under
  that plan's test-only setting that provokes close calls (about 20 lines, half an hour). The engine's counts
  (`SamplerBase::latentStepCounts`, 64-bit) run from each chain's start, so a per-run field is filled as the R run fills
  its `close.calls`: each chain's count read before the run and subtracted after it.
- If this plan merges first: S3 has no close-call warning to move, and approximate-draws' S5 routes it. If the field is
  ruled by S3's start, S3 adds it written as zeros, true until the route exists, and approximate-draws' S2 fills it
  (about 20 lines, priced there); S3's share is the field, its fold and a zeros arm (about 15 lines, a quarter hour).
- If the field is not ruled by S3's start, S3 adds nothing for it. A later ruling appends it: `dbarts_results` and the
  info struct are led by `structSize`, the library writes only fields whose end lies within the caller's size, and no
  consumer defines `DBARTS_REQUIRE_EXACT_ABI` (stan4bart's src, grepped by the critique), so no consumer rebuilds for it.
  The append re-bakes the token; before 1.0-0 it moves no version constant, after it it bumps the minor version (the
  header's own rule).

What the field holds is approximate-draws' to restate when it asks: its plan recommends two per-chain arrays (route
steps and close calls), while its S2 as built counts four per chain (steps, rejections, rejection splits, close calls).
The conditional work is at most about 35 lines and 0.75 hour (if approximate-draws merged first), else about 15 lines
and a quarter hour, and is not in the totals below; the header-text test and the linear-leaf arm, about 25 lines and
half an hour, are.

Gates: as S2a, plus test-capi.R under ASan on the R-loaded path, tests/cpp's standalone consumer under ASan and ThreadSanitizer
for the two-thread, worker-exception and getInfo-from-a-hook arms, on the x86 leg LeakSanitizer (C-created handles are new
owners); the header-compiles target; `sh tools/check-api-hash.sh`; the exact gates of .github/workflows/exact-gates.yaml in
`quick`, level-shift-exact.R's arms among them.

Budget (2026-12-13): ~4,100 lines (header +800/-330 with the test-only append ~90, the weights and trials prose, the facts
struct with its forest element and the during-run, hook and non-finite prose; C_interface.cpp ~700 with getInfo, the stride
writes, the eleven accessors gone and the generated guard; build units ~330 with both callbacks' catch; engine stop record
~60; bridge ~180 with the misuse record's removal and the classed raise; consumer.c ~1,000 against its 1,778 lines;
test-capi.R ~560 against its 2,979; tests/cpp ~720; workflow ~20; docs ~170; after the seventh critique, the jump type,
the entry-kind trait and the snapshot ~70, the two in-tree consumers ~40, the new arms ~60). Agent ~27, review ~9, gates
~6.5: ~42.5 hours. Added 2026-12-17: the header-text test and the linear-leaf arm, ~25 lines and ~0.5 hour, to ~4,295
lines and ~43 hours.
The 2026-12-13 share is ~770 lines and ~6 hours: callback statuses for the hook and the run-time rule ~360 lines and 3.5
hours, NOT_FINITE ~120 and 1, the guard's move ~90 and 0.5, the larger test files' rewrite ~200 and 1. The facts struct is ~420 of those lines and ~5 of those hours: the ~270 and 3.5
of the fifth amendment, and dec-B639's element, ~150 lines and 1.5 hours (header ~25, library ~25, consumer.c and
test-capi.R ~60, the spec-append arm ~40), above the ruling's "about 70 lines" by its test arms; with S-B landed, the flat
run's scratch and kIsSampled are read, not estimated, and consumer.c's six more accessor calls are counted.

As built (2026-12-23; the calls are dec-A661). The guard is [`Guarded`](../../src/C_interface.cpp) over each body, its kind
from [`EntryKind`](../../src/C_interface.cpp); what it asks of the program around it is [host.hpp](../../src/host.hpp). Where the
build left the text above: a callback's exception is caught once, in [`CallbackGuard`](../../src/bridge_core.hpp), and kept there
for its chain, the engine's [`CallbackStop`](../../src/bartcore/facade.hpp) naming the callback, chain and value; the snapshot is
the holder's, taken by its `run`; `spec-append` makes its longer header and sources with
[append_spec.awk](../../tests/cpp/append_spec.awk), so the shipped header has no test-only block; the standalone build now
chooses the vector routines itself, null there until then; and `standalone-draws` compares the C programs' draws with R's.
No close-call field: none was ruled. The review's fixes: every struct a caller sizes is read by one set of rules
([`SizedStruct`](../../src/bridge_core.hpp)); `predictPartition` is a function-local thread_local, since gcc for Windows does not
link one at namespace scope; the warnings after a run own no memory; and the stubs carry the compiler's unused-result
attribute, held by `header-compiles` over C99 to C23 and C++11 to C++23. `dbarts_sampler_destroy`'s does not since
dec-A673.

### S4: the consumer ports (stan4bart, treatSens)

Each in its own checkout, on a branch, against a private library of the S3 tip, its CI's dbarts reference set to the branch
while in review. Revised on 2026-12-13 from stan4bart main 6cdbe50 and treatSens master cc2b99a (read, src/init.cpp and
treatSens' src).

stan4bart: every call it makes on a sampler returns a status under dec-B902. The fallible calls in src/init.cpp (run, at
the fit's start and in the sampler's step, sampleTreesFromPrior, setOffset, setSigma, predict, setTreeStorage twice,
printTrees, setVerbose, setDrawCallback) wrapped in `DBARTS_R_CHECK`, with two exceptions. Its only destroy is in
`~Sampler()`, run by `samplerFinalizer` (`R_RegisterCFinalizerEx`), where an R jump must not start: there the status is
tested and dropped, never raised (the seventh critique's finding 7). The run inside its own `R_UnwindProtect` keeps its
`raiseChainFailure` for CALLBACK_FAILED (its callback and hook record their own failure, the BINDING rule); when no chain
recorded a failure, `raiseChainFailure` falls through to `DBARTS_R_CHECK` on the run's status, so an interrupt and nfsc's
classed condition reach its user as they do today; `setSweepHook`'s `== 0` test becomes `!= DBARTS_OK`; its twelve one-fact calls (numChains three
times, numPredictors three, numSavedSamples twice, numObservations, numTestObservations, kIsSampled, numTrees of forest
0) read from one `dbarts_sampler_getInfo` per function, printTrees' tree count through an array of one `dbarts_forest_info`
(dec-B639): `dbarts_forest_info forest = DBARTS_FOREST_INFO_INIT;`, the INIT'd info's `forests = &forest` and
`forestsLength = 1`, `DBARTS_R_CHECK(dbarts_sampler_getInfo(fit, &info))`, then `forest.numTrees`. Its chain-view code
(drawSharedLevelShift's switch on OK, UNSUPPORTED and INVALID_ARGUMENT, setSigma's and setOffset's `< 0` tests) compiles
unchanged under the typed returns (Calls made, 55); getLatents it does not call. Its R code's empty-design check, which the
fourth review's S-F moves ahead of the call (TODO stan4bart-empty-bart-guard), is R code beside this port, not in its files.
The counts are main 6cdbe50's: S4's implementer recounts stan4bart's call sites at S4's start, since its logistic-family
branch adds `levelMoveSupported`, a second `setSweepHook(...) == 0` test (inverted once OK is 0) and a run under
`R_UnwindProtect` whose status is ignored, each ported as above.

treatSens: run three times (bartTreatmentModel.cpp and twice in sensitivityAnalysis.cpp), setResponse four times, setOffset, setSigma, setVerbose twice, setNumThreads twice and destroy
twice (both on normal paths, not finalizers), wrapped likewise; it registers no callback and reads no fact.

Each suite run (stan4bart's tinytest, recompute-exactness and compare-posterior; treatSens' testthat, test-08-interrupt.R
among them), R CMD check, and revdep-smoke dispatched on the dbarts branch tip with both branches, bartCause included, all
green; S4 and revdep-smoke build both consumers from source against the S3 tip, never from a cached binary. They merge right after
dbarts' merge, their dbarts reference back to main, in the order of
[ABI events and rebuild order](#abi-events-and-rebuild-order).

Budget: stan4bart ~140 lines, treatSens ~50. Agent ~4.75 and ~3, review folded into S3's reviewer reading both diffs, and
the recount: ~8 hours.

### S5: records

The board's items (vdorie/1; the root TODO only points there): host-neutral-engine and capi-sampler-info moved to Done
(dec-B615, dec-B639 and dec-B902, built in S3); capi-unwind-protect's sweep-hook arm closed by S3 (Calls made, 57), the
item closed if nothing else is left in it; python-bindings' body updated (the engine is R-free below the bridge; what a
binding still owns: ingestion, resolution, its own build unit and the standalone recipe); host-wording-sweep is Done
already; docs/plans/python-bindings.md's Context; the feature
matrix's reach column for the flat header; INDEX rows; NEWS's 1.0-0 entry for compiled consumers; the Landing note and
dec-A entry for the main feature's calls. Doc-freshness only.

## Tests and gates

Per slice above; across both features, run independently of the implementer on each slice's own library, `--preclean` on every
install (the facade's virtuals do not change, but every creation route does):

```
R CMD INSTALL --preclean -l <lib> .                       # and --configure-args=--enable-reference-build for the snapshots
cd tests/cpp && make && ./test_bartcore                   # S1's all: header-compiles, the libR suite and nmath grid,
                                                          # r-math-symbols, standalone-config, standalone-math
make standalone-draws                                     # S3: the C programs, no symbol of R's in them, against R's draws
R_LIBS=<lib> Rscript -e 'tinytest::test_package("dbarts", lib.loc = "<lib>")'
R_LIBS=<lib> Rscript benchmarks/R/equivalence.R compare --bitwise --strict-coverage benchmarks/baselines/<current>.rds
R_LIBS=<lib> Rscript benchmarks/R/bcf-equivalence.R compare --bitwise benchmarks/baselines/<current>.rds
R_LIBS=<lib> Rscript benchmarks/R/multinomial-equivalence.R compare --bitwise benchmarks/baselines/<current>.rds
  # every scenario "identical draws (same RNG stream)", none skipped, no "max |z|"
# the four test-reproducibility-*.R files on the reference build, run_test_file each
Rscript -e 'lintr::lint_package()' && air format --check . && Rscript tools/check-rc-codoc.R . \
  && Rscript tools/check-win-drift.R . && Rscript tools/check-doc-freshness.R . \
  && Rscript benchmarks/R/mutation-battery.R verify-anchors
R CMD build . && tar tzf dbarts_*.tar.gz | grep standalone   # expect nothing
R CMD check --as-cran <tarball from a clean copy>
sh tools/check-api-hash.sh                                 # "no release tag, skipped"
gh workflow run rchk --ref host-neutral-engine             # no finding; the bridge's PROTECT balance after each slice
```

plus sanitizers on tests/cpp and on the R-loaded path ([Gate hygiene](README.md#gate-hygiene)), and the x86 leg before landing
each slice (tests/cpp plain and with ASan, UBSan and LeakSanitizer, tinytest, the trio recorded on the base tip there and
compared --bitwise, the nmath grid at the relative floor).

## Mutants

The reviewer of each slice runs these; each must fail the named gate, and is reverted with a `touch`. S1's four were run by
its review and are recorded as run:

1. S1: one model.hpp pnorm site's lower-tail flag flipped. The plan named the probit and aft equivalence scenarios, a wrong
   premise: in probit and aft the engine's pnorm feeds only the log-likelihood channel, which the equivalence harnesses do not
   record, and their draws come from random.c's truncated normal samplers. As run: (a) the probit log-likelihood's flag
   swapped left the equivalence scenarios identical and was killed by tests/cpp and test-capi.R's log-likelihood arms; (b) the
   near-tail flag in `logStandardNormalMass`, which the monotone leaves read, moved monotoneleaf and monotonejoint (|z| 3.28
   and 1.83) and failed six tests/cpp checks. A later slice that moves a pnorm site gates it by those, not by the probit or
   aft scenarios.
2. S1: a constant in the copied qnorm changed - the nmath grid (as run: qnorm 9 points at 1 ulp, qt 4 at 3 ulp).
3. S1: the copy compiled with `-ffp-contract=off` - the nmath grid's bitwise gate on the reference host (as run: 8,673 of
   36,093 points off; the 1e-13 floor passes it).
4. S1: `ext_qnorm` mapped to the copy in the R build - no scenario moves (as run: 55 of 55 identical), so the gate is
   `r-math-symbols` reading the R build's symbols by `nm`, which fails.
5. S2b (revised after the seventh critique, finding 4; Calls made, 63): `createSamplerOrRaise` left to prefix a `Refusal`
   with "sampler creation failed: ", with the R parse's variance calibration refusal removed so the build stage's
   refusal is reached from R - S-D's tinytest pin, which then reads the prefixed build-stage words. (The 2026-12-13 S2a
   form, a context catch prefixing a refusal, cannot be built: no validator runs under such a catch.)
6. S2a (revised after the seventh critique; its seed-pin half dropped, no validator running inside a bracket):
   `callRaisingExceptions` removed from one `unwindProtect` body that calls a validator - the thrown refusal crosses R's frame (on arm64 macOS silently, the
   critic's probe: the cleanup never runs), caught by test-bridge-exceptions.R. As run 2026-12-19, on arm64 macOS and
   on x86 Linux: not silent on either, R crashing as it raises the refusal, which is the sign (Calls made, 71).
7. S2a: a dense column read in the block its kind selects instead of through the channels - tests/cpp's translate unit and
   the mixed-container tests; consumer.c's packed-blocks arm once S3 ships the field.
8. S2b: one spec field (perturbProbability) not copied into the options - the field coverage suite, and the perturb scenario.
9. S2b: `chainSeeds` ignored in favor of `seed` - every unseeded tinytest snapshot and the C-versus-R identity arm.
10. S2b: one R-worded refusal moved behind the spec fill, reworded by the shared stage - its tinytest pin.
11. S3: setSigma's refusal returning OK - consumer.c's status arm.
12. S3: the thread's message not written on one entry - consumer.c's message arm.
13. S3: `dbarts_R_raiseStatus` raising an error for an interrupt, or an interrupt for a time limit - test-capi.R's two arms.
14. S3: `predictPartition` left process-wide - the two-thread arm under ThreadSanitizer.
15. S3: predict's join rethrowing an allocation failure as FAILED - a tests/cpp unit whose worker throws `std::bad_alloc`.
16. S3: getSigmas writing chain 0 to every slot - its two-chain arm.
17. S3: two spec fields swapped in the header - the build's static_assert against the re-baked hash.
18. S3: destroy on a C-created handle releasing the engine only - LeakSanitizer on the x86 leg.
19. S2b: the build reading a field past a 1.0-sized `structSize` instead of treating it as zero - the `spec-append` target's
    1.0-sized consumer (its draws move or it is refused).
20. S2b: the zero-tail check dropped, a nonzero appended byte accepted - the `spec-append` target's refusal arm.
21. S2b: the 1.0 tree fields read under `numForests` > 0 - the two-forest arm against the BCF scenario.
22. S2b: MULTINOMIAL accepted at C creation - consumer.c's reserved-family arm.
23. S3: a negative callback return mapped to STOPPED - consumer.c's negative-return arm.
24. S3: a positive return mapped to CALLBACK_FAILED - the positive-stop arm (and `DBARTS_R_CHECK` raising for a deliberate stop).
25. S3: the worker trampoline's catch removed - the worker-exception arm (the process ends).
26. S3: the inline catch dropping `what()` - the inline-exception arm's message check.
27. S3: the first chain to return named instead of the lowest failing one - a two-chain arm where both fail, run 20 times.
28. S3: a failure leaving the previous message in place when it cannot form one - a tests/cpp unit that arms an allocation
    failure in the message path and reads an empty message, then `DBARTS_R_CHECK` raising the status words.
29. S3: `dbarts_statusString` missing one status's words - its tests/cpp unit (and the X-macro makes the omission a build error).
30. S3: `dbarts_R_raiseStatus` writing its own text for UNSUPPORTED - test-capi.R's arm comparing the R message with the neutral
    one.
31. S2b: `trials` not handed to the engine, a binomial read as 0/1 - the field coverage suite, and S2b's binomial creation twin.
32. S2b: a non-NULL `trials` accepted off LOGISTIC - a tests/cpp unit of the build stage (S2b) and consumer.c's trials refusal
    arm (S3).
33. S2a (revised 2026-12-13 and after the seventh critique): `refuseCountOverCap` throwing a plain `std::runtime_error`
    instead of a `Refusal` - tests/cpp's suite "bridge_core" (2026-12-19: since call 70 the flat route shows it before
    S3 too, the entry's name printed twice), and from S3 the flat route's status arm (FAILED where INVALID_ARGUMENT is
    read); on the R route the mutant is equivalent, `callRaisingExceptions` raising `what()` either way.
34. S3: `usesVarianceForest` answering `usesDart` - test-capi.R's variance-forest arm (critique amendment 1's mutant, moved
    to the field).
35. S3: `usesStudentResidual` reading `carriesShape` - the Student-t arm and the nbinom arm, against the preset
    `results.residualDf`.
36. S3: getInfo writing a field past the caller's `structSize` - the short-struct arm's sentinel.
37. S3: a forest element written for every forest whatever `forestsLength` says - the short-array arm's sentinel (and
    R-loaded ASan).
38. S3: getInfo reading `numSavedSamples` or `kIsSampled` from a copy taken at creation - the re-read arms after a run and
    after setLeafPrior.
39. S3: two info fields swapped in the header - the build's static_assert against the re-baked hash, as mutant 17.
40. S3: a plain `std::logic_error` mapped to FAILED - the re-entering callback's arm, which reads INVALID_ARGUMENT.
41. S2b: the build stage's variance calibration check dropped - a tests/cpp unit of the build stage over the extension's
    variance group at df 2 and two trees; R's pin from S-D holds either way, the parse raising first.
42. S3: the elements indexed by the library's `sizeof(dbarts_forest_info)` instead of the caller's `forestStride` - the
    larger-stride arm (element 1 found at the wrong offset, a tail sentinel overwritten).
43. S3: every element field the library knows written whatever `forestStride` says - the `spec-append` target's 1.0-stride
    unit (the next element's `numTrees` and the closing sentinel overwritten), and R-loaded ASan on the larger-stride arm's
    neighbor.
44. S3: a stride of 0 accepted with an array - the stride-0 refusal arm (every forest written onto element 0, the status OK).
45. S3: the stride checked when no element would be written - the `dbarts_sampler_info_init` arm with no array, refused
    where it must succeed.
46. S3: elements written past `numForests` up to `forestsLength` (a zeroed count in the long array's slots 2 and 3) - the
    long-array arm's sentinels.
47. S2a: one validator site in a protected parse function returning early on success before its UNPROTECT (the split's
    moves are where it can happen now that no site is wrapped) - rchk on the branch tip, and R's "stack imbalance" warning
    counted in the suite run that reaches it.
48. S3 (added 2026-12-13): the guard's during-run check skipped for one entry (setOffset) - the hook arm that calls it at one
    and two threads, which reads INVALID_ARGUMENT and the chain's offset unchanged.
49. S3 (revised after the seventh critique, finding 2): getInfo refused during a run - the hook arm reading getInfo; and
    getInfo calling the sampler's live shape during a run instead of the snapshot - the two-thread getInfo-from-a-hook arm
    with k sampled, under ThreadSanitizer. (The earlier second half, `numSavedSamples` read live, is equivalent to the
    correct code: the count moves only after the join.)
50. S3: `bartcore::NonFiniteSweep` caught as a `std::runtime_error` (FAILED) because its catch is ordered after the base's -
    the flat non-finite arm reading NOT_FINITE, and test-capi.R's arm reading the classed condition.
51. S3: the sweep hook's negative return mapped to STOPPED - the hook's -1 arm; its exception left uncaught on a worker -
    the two-thread hook-throws arm (the process ends).
52. S3: `dbarts_sampler_destroy` freeing a sampler during its run - the arm that calls it from a hook, under ASan.
53. S3: a run's failure message prefixed with the entry or counting chains from 0 - consumer.c's callback-failure arm on
    chain 2 of two, which reads "chain 2" and no "dbarts_sampler_run:".
54. S3: the inline sweep hook called outside `R_UnwindProtect` - the arm raising `Rf_error` from a hook, whose second run
    is refused as still in flight.
55. S3 (finding 1): the guard's catch-all taking a `PendingJump` (the jump turned into FAILED) - the arm in which an inline
    draw callback calls `Rf_error`, which then reads a status, not R's own error; and the run's warnings emitted inside the
    guard's try block - the `options(warn = 2)` arm under ASan.
56. S3 (finding 9): getInfo's `entryKind` set to SAMPLER - the getInfo-from-a-hook arm, which reads INVALID_ARGUMENT;
    destroy's set to SAMPLER - the `dbarts_sampler_destroy(NULL)` arm, which reads INVALID_ARGUMENT; a list entry given no
    kind - the build fails.
57. S3 (finding 3): level-shift-exact.R's hook test left at `!= 1` - exact-gates in `quick`, which errors at setup.
58. S3 (added 2026-12-17): the guard's map sending `NonFiniteSweep` with the quantity `linearLeaves` to FAILED (a test of
    the quantity before the type) - test-capi.R's linear-leaf arm (the large-offset logistic `dbarts()` fixture of S3's
    2026-12-17 block), which reads NOT_FINITE and, through `DBARTS_R_CHECK`,
    `dbartsNonFiniteSweepError`.
59. S3 (added 2026-12-17): `numSavedSamples`' comment or `dbarts_lastErrorMessage`'s block missing its ratified sentence,
    or a word of either changed - test-capi.R's header-text arm, which reads the installed dbarts.h and finds each
    sentence once.

## Interaction with the other pending plans, and order

Standing on 2026-12-13 (main 0db6eb9cb; read from the INDEX, the board and `git log 7e7edb526..main`), brought to
2026-12-17 (main 26fef62a9) where a bullet says so. The entries below this block that say "building", "in review" or "no
plan yet" are the 2026-11-07 record; what has happened since:

- Landed between 0db6eb9cb and 26fef62a9 (2026-12-17), besides those below: the linear leaf's square-root factor and
  rounding check (dec-B938, dec-B949, dec-B955; dec-A577), whose stop is `NonFiniteSweep` with the quantity
  `linearLeaves` and a clause in dbarts.h's run paragraph, so S3's NOT_FINITE covers it (Calls made, 64); and
  dbartsControl(rescaleTrees = ) (dec-B940, dec-B951, dec-B952; dec-A576), a move setting read at creation into
  `SamplerOptions` and live through the control setter, which S2b carries in the extension (Calls made, 67). Neither
  adds a shared refusal or a header entry. S2a's recount at its start takes the bridge as they leave it.

- Landed between 26fef62a9 and 965322459 (2026-12-19), in src/, inst/include and tests/cpp: one commit, a3f9822c2, the
  non-finite stop's two cause endings (src/bartcore/sweep_check.hpp and tests/cpp/test_sweep_check.cpp). S2a: none, no
  shared refusal in it. The model-frame feature (pull request 103) changes no C or C++. S2a's recount on this base: 114
  bridge lines (74 call sites, 22 definitions, 18 using-declarations) and 22 flat (13 call sites, 9 using-declarations),
  the lines unmoved since 0db6eb9cb, and no catch site or bracket between any call and its guard.

- Landed since the sixth amendment, each taken as it stands: rchk-findings (dec-A271), small-rulings-1107 (dec-A272),
  frequency weights (dec-A276), state-basis-levels, multinomial-setdata (dec-A541; the dec-B640 slice below), threaded-chains
  (dec-A453, dec-A508; the sweep hook, the chain view, the channel mask, the during-run refusal), level-shift-capi
  (dec-A532, dec-A555 to dec-A557; the view's drawSharedLevelShift), the compiled fit callback (dec-A545, dec-A552), the
  flat guard (dec-B787) and the R guards (dec-A426), gp-leaf-k-zero (dec-A548; the equivalence baseline re-recorded),
  k-infinite-draw (dec-A558) and the index audit (dec-B931). What each puts where a slice writes is in
  [Context](#context) and the slices; none adds a shared refusal outside the twenty-two S2a counts, and the header's
  changes are the ones [The header diff](#the-header-diff) now starts from.
- non-finite-sweep-check (branch nfsc-plan, read at 924098f7b and re-read at its tip defbad17c after the seventh
  critique: since 924098f7b its commits touch R (partialDependence.R, xbart.R), tests, sweep_check.hpp (the fields made
  const, a quantity of none refused), combiner.hpp and seven lines of R_interface_bartcore.cpp, and leave dbarts.h,
  C_interface.cpp, R_interface_exceptions.hpp, `stopNonFiniteSweep` and `raiseNonFiniteSweep` as read; board
  item non-finite-sweep-check, dec-B928, dec-B935): LANDED 2026-12-13 (dec-A563), its S2 since (dec-A575: the values a
  draw reports checked every sweep, no header change). It adds `bartcore::NonFiniteSweep`, src/bartcore/sweep_check.hpp, `CapturedError`'s
  fields, R's `dbartsNonFiniteSweepError` and `dbartsKDivergenceWarning`, and two comment paragraphs in dbarts.h with
  no token move; its flat run raises the classed error unprefixed, every other flat error keeping its prefix. S2a: no
  shared refusal; its R raise moves to the SEXP-facing half as it stands. S2b: none. S3: the flat run's raise becomes
  NOT_FINITE and `dbarts_R_raiseStatus` raises the same class (Calls made, 53; [The non-finite sweep](#the-non-finite-sweep)),
  about 120 lines and an hour, counted.
- sampler-core-and-family-records (planned, not built; dec-B763, dec-B767; board item sampler-core-and-capabilities):
  it comes after S2b and before S3 (dec-B1006), and it changes no header line. It moves engine facts into one record
  per kind of response, which S3's getInfo reads for `family`, `usesStudentResidual` and `kIsSampled`.
- approximate-draws (board item approximate-distributions; brought to 2026-12-17). S1 LANDED on main 2026-12-13
  (5360145, dec-A561); S2a is final on branch approximate-draws-2 (93567b11f, dec-A580); S2 is in build on
  approximate-draws-s2 (read at dd4736aba, dec-A581, under dec-B954, and its moves to 42d944997 since: dbarts.h and
  C_interface.cpp unchanged, `attachCloseCalls` protecting its allocation, the counts 64-bit, `SamplerShape` gaining an
  internal `holdsPolyaGammaLatents`), with S3, S4 and S5 to follow; the feature merges once, at
  its end (dec-B494, its call 6). Its S2a marks are set in the engine wherever a row's fit or offset changes outside a
  sweep (setCutPoints, the chain view's setOffset and the level move among them, all through `Chain` and the response
  model); S2a changes no file under inst/include and no bridge or flat file. Its S2 as built adds, against main: one
  comment paragraph in `dbarts_sampler_run` (the close-call warning, no token move); the flat run's close-call warning
  (`raiseCloseCallWarning` in src/C_interface.cpp, raised after the k-divergence warning, at most once per sampler by
  the holder's `closeCallsWarned`, R's `dbartsCloseCallWarning`); the engine's per-chain counts
  (`SamplerBase::latentStepCounts`, `std::int64_t`, counted from each chain's start) and four R-only bridge entries
  (`bartcore_getLatentStepCounts`, `bartcore_setLatentMethod`, `bartcore_setLatentTestSettings`, and the test entry
  `mathLibrary`) with `close.calls` on R's run result. It adds no flat
  entry, no field of `dbarts_results` and none of any other header struct. What it means here:
  - The close-call count: approximate-draws never adds a reader entry. If the maintainer rules a header field before
    S3, it is a field S3 adds (Calls made, 44), to `dbarts_results` under that plan's recommendation, a per-run field
    (two per-chain arrays, this run's route steps and close calls), or to the info struct under its other option; S3
    writes it as zeros if this plan merges first, approximate-draws' S2 filling it, or fills it from the count, taken
    before and after the run, if that feature merged first. Not ruled on 2026-12-17; unruled by S3, S3 adds nothing and
    a later ruling is an append no consumer rebuilds for (S3 ([Slices](#slices)), [Open calls](#open-calls)).
  - The setting: Calls made 35 both ways. That feature first: S2b carries the method and the tolerance in the
    extension. This plan first: S2b carries nothing for it and its S5 appends them under invariants 1 to 3 (priced in
    its S5).
  - The warning: [Statuses](#statuses) and Calls made 14 both ways. That feature first: S3 moves its flat close-call
    warning to the warning routing. This plan first: its S5 routes the warning through S3's routing.
  - S2a: its marks touch the chain view's setOffset body and the level move, not their signatures; S2a here meets none
    of it. S2b: approximate-draws' setting parse, as above. S4: nothing; no consumer reads a close-call count today.
- capi-unwind-protect (board, Backlog): its sweep-hook arm is S3's (Calls made, 57).
- stan4bart's logistic-family S0 (stan4bart branch logistic-family at ccc1d4a, its plan docs/plans/logistic-family.md;
  dec-B925; LANDED on main, 50fd38d74, dec-A567, and stan4bart's S1 since, dec-A571): a dbarts engine slice, under 40 engine lines (`sharedLevelShiftApplies` admits a logistic
  response), two sentences of dbarts.h's chain-view prose, about 100 lines of tests/cpp, test-capi.R's compiled consumer
  gaining a logistic sampler, and about 250 lines of logistic arms in benchmarks/R/level-shift-exact.R, run by
  exact-gates. Placed after non-finite-sweep-check and before S2a (Calls made, 62). S2a: none. S2b: none. S3: its
  level-shift-exact.R arms and test-capi.R's logistic sampler join the files S3 ports to statuses (finding 3), about a
  quarter hour more; its header sentences are carried into the status form. Its S1, in stan4bart, adds
  `levelMoveSupported`, which S4's recount takes.
- bridge-rng-brackets (dec-B792, revising dec-A426's call 4; board Backlog, not built): deletes the R bridge's
  `GetRNGstate`/`PutRNGstate` brackets that draw nothing and the hand catch sites around them, about 50 lines out, keeping
  `createChainRngs` (unseeded) and the latent-variable helper. S2a: its recount table has fewer rows to show empty; landed
  first, S2a takes the shorter bridge; after S2a, it rebases over the split, about half an hour. S2b: the creation brackets
  it keeps are the ones Calls made 63 places the build-stage refusals ahead of. Either order works; before S2a is cheaper.
- test-mutations (board item, In Progress; plan on branch tm-plan at 73849533a, not built; dec-B941 to dec-B944; added
  2026-12-17): dec-B942 has a running sampler's at() test offset follow every write of the training offset, from R,
  through `dbarts_sampler_setOffset` or by a sweep hook's per-chain setOffset and level move, the engine adding each
  setting's change to the offset terms; dec-B908 keeps the flat API's test count flat. Read from its plan only: no
  header entry or type changes; the flat setOffset's and the chain view's bodies change, not their signatures or
  statuses, and dbarts.h's setOffset prose may gain a sentence that S3 carries into the status form. S2a: none. S2b: if it
  lands first, an at()-linked test set is an R-only creation input the extension carries (about an hour); after, it
  writes that input into the extension itself. S3: its tests/cpp arm through test_capi.cpp's setOffset takes statuses.
  Its window (1.0-0 or after) is the maintainer's.

Order on 2026-12-17: non-finite-sweep-check and stan4bart's logistic-family S0 (Calls made, 62) have landed;
bridge-rng-brackets if it is built by then; then S2a and S2b, merged together (dec-A653); sampler-core-and-family-records
SC1 to SC3 (dec-B1006); S3, S4's ports right after; then the freeze. approximate-draws' S1 is merged; its S2a to S5
merge once, at that feature's end (dec-B494), so its whole merge comes before S2b only if that feature finishes first,
and this plan does not wait for it (Calls made, 65): each order's work is stated (Calls made, 14, 35 and 44; S3).
Nothing on the board now waits for this plan but python-bindings and release-reverify-sister-packages.

- S1 LANDED on main 2026-11-03 (dec-A260), before coefficient-prior-live, which rebased onto it with no conflict.
- forest-door (slices 1 to 3, with setmodel-parameters' slice 4) LANDED on main; this plan was rebased onto 8fce28568. What it
  moved: `ForestSpec` gained `share`, documented "No caller states it", the group derived by `forestSharers`, so the share left
  the sketched public element for the extension's R-only part; the leaf prior of a several-forest chain is the total the sharers
  divide, so the 1.0 leaf prior fields keep one meaning under several forests (invariant 4 and call 27 rewritten); the bridge
  gained the leaf-prior install on several forests and `setForestTreePrior`, which S2a's validator count and S2b's parse rework
  take as they stand. The math touchpoints, the three `runtime_error` sites and the two process-wide channels are unchanged.
- coefficient-prior-live LANDED on main 2026-11-05 (dec-A261), on this branch's base: the bridge entry `bartcore_setForestCoefficient`, registered in R_interface.cpp, with
  five R-only `Rf_error` lines, one of them `forestSdUnitMessage`, which creation raises too; `Chain::setForestCoefficientPrior`
  and its check `takesForestCoefficientPrior`; the facade and sampler virtual `setForestCoefficientPrior` and the combiner's
  `setForestAmplitudePrior`; in R, setForest's amplitude (R/forestDoor.R), `$setModel`'s coefficient refusal
  (R/fittingLevel.R), and R/model.R's `leafPriorGivesNoSize` and `refuseSizelessCoefficient`, which
  [`resolveSamplerSpec`](../../R/spec.R) now calls at creation with unchanged words. S2a: it adds no shared refusal call (74 and 12 lines, as on main); its entry is neither a creation route nor
  a flat entry and keeps raising, its lines joining the R-only set. S2b: no record slot and no creation read change ("No draw
  moves for any call taken before"), so `ForestRecord` mirrors forest-door's records, and the sizeless refusal stays R's,
  raised before the spec fill. S3: nothing, no flat entry writing a live forest. S1's qt serves its live restatement through
  `forestMapEntry`.
- hurdle-completion LANDED on main (dec-A262; R only): it changes no
  file under src/, inst/include, tests/cpp or standalone/ and nothing any slice here rewrites. Its new tinytest files and pins
  join the full suite S2a to S3 must hold unchanged; inst/NEWS.Rd and TODO are textual neighbors only. Its 0/1 weights reach the
  probit part as R's mask, through no bridge refusal S2a converts.
- latents-first LANDED on main 2026-11-05, slices 1 to 4 (dec-B586, dec-B589, dec-A263), as its plan read. Its overlaps,
  slice by slice:
  - S2a: R_interface_bartcore.cpp's state region. Its 2b retires [`storeState`](../../src/R_interface_bartcore.cpp)'s
    `weights.digest`, `weights.zero` and `survival.digest` writes, the digest encoders, and
    [`setState`](../../src/R_interface_bartcore.cpp)'s reads and reconciliation, about 140 lines. None calls a shared refusal and
    setState is no creation route, so S2a inherits the shorter setState and moves its declaration to the SEXP-facing half as is.
  - S2b: none in code. Creation keeps its deterministic latent starts and draws nothing, and the retired state attributes are
    no creation record the extension holds. It inherits the baselines latents-first records again (one snapshot file, the
    trio's three).
  - S3: facade.hpp and sampler.hpp, from which its 2b removes `weightsDigest`, `survivalDigest`, `reapplyWeights`,
    `zeroWeightRows` and `reapplySurvivalStatus` with their virtuals; S3 adds no virtual, and its predict join,
    `predictPartition` and the stop record sit beside them. [`Chain::runSweeps`](../../src/bartcore/chain.hpp), which its 2a
    reorders, the latent draws first with their cancel point kept: the draw callback still fires at the record, the sweep's
    last step, where S3's stop record and catch go. dbarts.h: its slice 3 writes the getLatents sentence and the run's
    interrupt paragraph (a stop inside the latent draws, which now open a sweep, leaves no tree of that sweep drawn), which S3
    carries into the status form. tests/cpp's test_facade.cpp, test_sampler.cpp and test_state.cpp, where it retires spies and
    twins and S3 adds its units in files of their own. It landed first, so S3 rewrites settled text.
- The fourth review's slice S-D, R surface (dec-A264), LANDED: the bridge's `refuseVarianceCalibration` (a variance forest's
  calibration refused at small df and few trees) and parseModel's infinite-df refusal, both R-worded in the creation parse.
  S2a: no shared refusal; both stay in the SEXP-facing half, raised before the fill, their lines among the 421. S2b: the build
  stage repeats the variance calibration check in neutral words over the extension's variance group (Refusals, mutant 41),
  so a C creation meets it. S3: nothing.
- The fourth review's slice S-F, second R surface (dec-A265), LANDED: R only, nothing under src/, inst/include or tests/cpp.
  Its pins join the suite; its TODO stan4bart-empty-bart-guard is S4's note.
- The fourth review's slice S-A, engine robustness (dec-A266), LANDED; the hash did not move. What it put where this plan
  writes:
  - S2a: the state floors (the engine's `drawnScalarsAreValid`, its k checks among them), which the bridge's setState and
    warm start report in R's words with the warm-start value refusal (`WarmStartResult::valueMismatch`), and the
    sweep-closure entry's `checkSweepBuffer` (an R entry): none a shared refusal, the R words moved to the SEXP-facing half
    as they stand. The generator's state check (src/external/random.c) is compiled as is by the standalone build.
  - S2b: none; creation's parse is untouched.
  - S3: [`Sampler::run`](../../src/bartcore/sampler.hpp)'s re-entry guard and running flag, a `std::logic_error`, which S3
    maps to INVALID_ARGUMENT (Calls made, 43; mutant 40), its stop record sitting beside them; the moves taking back their
    proposal and the rebuild settle paths in chain.hpp and moves.hpp, which make the statuses table's run and
    sampleTreesFromPrior rows state what S-A pins (a stopped run drops the saved trees it wrote; after OUT_OF_MEMORY every
    forest's totals equal its trees and the chain runs on); its dbarts.h text (the stopped run, the state and warm-start value
    refusals, the sweep-closure buffer rules), which S3 carries into the status form; tests/cpp's test_alloc.cpp, whose
    harness S3's OUT_OF_MEMORY arm for the flat run reuses.
- docs-10 LANDED its R share (strings and code comments name the code that runs the BART sampler inside a larger sampler, or
  the caller); its dbarts.h share is S-B's. This plan's new prose follows it. The build-environment names the plan holds
  (`DBARTS_HOST_STANDALONE`, src/host_r.cpp, standalone/host_standalone.cpp) are a different sense, which build, not who
  calls, and stay.
- The fourth review's slice S-C, prior predictive, LANDED on main 2026-11-07 (9a144199b, records 980bc50f9, dec-A269): the
  engine entry `sampleHyperparametersFromPrior` (chain, sampler and facade virtual; `DartPrior` drawing alpha and the split
  weights from its prior), with two `std::invalid_argument` sites; the bridge entry `bartcore_sampleHyperparametersFromPrior`
  (an R entry, registered in R_interface.cpp; two R-only `Rf_error` lines, one forwarding the engine's captured refusal
  after its frame's C++ objects are gone, and a poll after a call that made joint draws); tests/cpp's test_alloc.cpp DART
  joint-draw arm and test_moves.cpp units. S2a: its lines join the R-only set, moved to the SEXP-facing half as is; no
  shared refusal. S2b: none in code; it is no creation route and adds no field, and test-prior-predictive.R's exact-prior
  arms check the prior fields a spec-built sampler carries. S3: no flat entry; its virtual sits in facade.hpp beside the
  predict join, its `invalid_argument` sites are reached from no flat entry, and its poll is one of the five the moved poll
  serves.
- The fourth review's slice S-G, sigest bases, LANDED on main 2026-11-07 (records 61f610bae, dec-A267): R only (R/utility.R,
  R/spec.R), nothing under src/, inst/include or tests/cpp; the equivalence and bcf-equivalence baselines re-recorded and
  renamed after the draw-changing commit as rebased, which the MANIFEST names. S2b takes the starting sigma R resolves, now
  regressed on each forest's basis, as the spec's `sigmaEstimate`, unchanged; every slice's gates run against those
  baselines or later ones. S2a and S3: nothing.
- The fourth review's slice S-B, draw channels, LANDED on main 2026-11-07 (fd78973ee, records cdb3fd26f, dec-A270); not an
  ABI event, dbarts.h changing in comments only, the hash unmoved. What it built: `Results` carries a per-draw stride for
  every draw-indexed channel (`logLikelihoodStride` among five new); `Chain::carriedChannels` states the channels the fit
  carries; `Sampler::provideObserverScratch`, called by `Sampler::run` only when a callback is set, points each carried
  channel the caller left NULL at one draw of per-chain scratch owned by the run's frame (dec-B600); `Sampler::kIsSampled`
  reads chain 0's forest calibrations, so it follows setLeafPrior and setModel, and `bartcore_run` and the flat run read it
  (dec-A270's bridge-03); a draw's sigma and `results.sigma` are NaN under a variance forest (dec-B601); the uniform grid
  stays finite over a span wider than `DBL_MAX`; `cutGridIsValid` requires finite ends and `bartcore_setCutPoints` refuses a
  non-finite cut in R's words (dec-B604); dbarts.h's PRESENCE AND ABSENCE paragraph, its results paragraph's k and
  log-likelihood sentences, `dbarts_draw::sigma`'s and `dbarts_sampler_kIsSampled`'s comments, and "caller" for every
  "host"; consumer.c's recording callback and test-capi.R's channel arms over four routes. S-B is done: nothing of it is
  left to land. What it hands this plan, all S3's but one:
  - the facts: the header's sigma sentence names no accessor, and S3 adds that `usesVarianceForest` predicts the NaN; S3's
    getInfo reads `kIsSampled` from the current computation; the one-fact `dbarts_sampler_kIsSampled` and its new comment
    go with the other ten, the comment's sentence moving to the info block and `dbarts_results`' "re-reads
    dbarts_sampler_kIsSampled" becoming a re-read of the struct; TODO capi-sampler-info is this plan's, closed at S5;
  - the flat run: S3 rewrites `dbarts_sampler_run` with the scratch in the engine, so the flat file holds none, and keeps its
    `results.k` rule under the status return; the stop record replaces the `stoppedByCallback` out-parameter and the relay's
    flag beside S-A's guard and the scratch in `Sampler::run`; the callback catch on the worker trampoline sees the scratch
    pointers S-B hands it, which tests/cpp's `testDrawCallbackCarriesEveryChannel` (each chain's blocks distinct and stable)
    holds under the catch;
  - consumer.c (1,369 lines, 50 one-fact calls) and test-capi.R (2,258 lines), which S3 rewrites for statuses with S-B's
    recording arms kept;
  - the caller's name: no "host" left in dbarts.h, so the release map's host-wording item folded into S3 is done, and S5 closes
    TODO host-wording-sweep if it is still open;
  - S2a (the one not S3's): the setCutPoints refusal is R-worded and no shared refusal, moved to the SEXP-facing half as is;
    the state's and donor's infinite-grid refusals reuse existing messages through the engine's floor.
- frequency-weights (dec-B563 to dec-B570, dec-B580; S1 to S3 built and S4 building, read at 831e0f434). On its tip the
  shared refusals are twenty, on 90 bridge lines and 13 flat (`refuseWeightedCountsOverCap`, `refuseWeightedTrialsOverCap`
  and `refuseBinomialResponseSwap` new, the last called from C_interface.cpp's setResponse), and the R-only `Rf_error` lines
  428; `ext_lchoose` and choose.c are built. Its call 37 refuses a binomial response swap as R's `$setResponse` does, so S3's
  support row gives UNSUPPORTED for it and INVALID_ARGUMENT for a value out of support; its call 36's setData refusal is
  R-only. Its overlaps:
  - S2a: the shared refusals it lifts or widens, about 200 bridge lines in all: `enforceBinaryWeightPolicy` (its S4: 0/1 on
    probit and ordinal, a logistic 0), `refuseCountOverCap` (its S2: the product cap at w > 1, its Refusal 8),
    `validateResponseSupport` (its S3: successes up to the trials), `refuseBinaryWeightChange` as its S4 leaves it, and the
    R-worded creation refusals of nbinom, ordinal and multinomial weights, which its S2 and S4 remove.
  - S2b: its S1's reading of the resolved `weights.type` model slot becomes the spec's `weightsType`; its S3's counts slot read
    under logistic becomes `y` and `trials`; the build's weights check is its resolution table; the field coverage suite takes
    both.
  - S3: the header's `weightsType` and `trials` and the getLatents frequency sentence; consumer.c's binomial and frequency arms.
    Its S3 has the flat setResponse refuse a binomial sampler's response swap through `refuseBinomialResponseSwap`, as R's
    `$setResponse` refuses it (its Refusal 15, call 37), so S3 gives that UNSUPPORTED and a value out of support
    INVALID_ARGUMENT.
  - S1's copy: its S3 added `ext_lchoose` and choose.c by the recipe in S1's section; S3's standalone consumer then links seven
    names.
  - No overlap: its engine work in model.hpp and the multinomial loop in combiner.hpp; predict's weights and predict's doors
    (R only, and the flat predict takes no weights); its reworded two-column refusals (R's data and xbart code); its R slices S5
    to S8.
  - Since 831e0f434 (read again at ab739157c, S1 to S7 built, S8's records written; S7 in its fix round, then the x86 leg,
    the SBC dispatch and its landing): no dbarts.h change and no new shared-refusal declaration; its bridge gains a binomial
    sampler's setData with counts (dec-B628) and loses the creation-time switch for nbinom's weights reading (dec-B632);
    S7 is gate-only (frequency-exact.R, the SBC arm), S8 records, and dec-B649's fit-time refusal of a factor count column
    is R's. By the wider grep its tip has 108 bridge and 21 flat shared-refusal lines and eight more R-only `Rf_error`
    lines than its base. S2a converts the refusals as it leaves them; S2b reads dec-B632 as the build's NBINOM rule; S3
    reads a binomial setData's row count in the facts re-read arm.
- rchk-findings (TODO rchk-findings; branch at 843470f35, two commits on c4ba5427a, reviewed LAND, CI and rchk running,
  landing next): the bridge's model parser protects its slot reads (`slotOrNull` results PROTECTed across allocating calls in
  parseModel, parseDartSettings, the move-record readers, the variance and forest record readers, `refuseVarianceCalibration`
  and `forestMessageName`, about 120 lines of R_interface_bartcore.cpp), and a debug-only count in chain.hpp moves into its
  check block. No draw, message or header change. S2a: those functions sit in the creation parse that stays R-side; where
  S2a wraps a validator call inside one, the protection stays balanced (mutant 47), and rchk joins every slice's gates.
  S2b: its parse rework reads exactly these functions and moves their outputs into spec fields, keeping each PROTECT pair;
  about half an hour more than on the unprotected form, counted. S3: chain.hpp's moved count is beside no S3 code.
  Rebase cost: a docs rebase now, the branch holding the plan only.
- state-basis-levels (dec-B647, revising dec-A210's call 6; plan at 5b068cceb, building): a stored state records each factor
  forest's level names and `$setState`, `copy()` and a reload put each coefficient on its own level by name. Its plan's
  call 1 puts the record in an R attribute, R matching the names and handing `bartcore_setState` one integer order per
  forest, the bridge reordering each chain's glue block; its alternative, the engine's state, is not taken there (the engine
  keeps no names). S2a: `setState` and `readAmplitudeGlue` move to the SEXP-facing half with the added argument as they
  stand; no shared refusal. S2b: none; a state is no creation input. S3: none; the flat API carries no state. Were the record
  put in the engine's state instead, it would still meet no slice here but S2a's move of `storeState`, at no added cost.
  Rebase cost: a docs rebase.
- small-rulings-1107 (dec-B642, dec-B643, dec-B646; branch at 2e170e9f1, in review): R only, nothing under src/,
  inst/include or tests/cpp. Its pins join the suite every slice must hold. Rebase cost: a docs rebase.
- The dec-B640 slice (TODO multinomial-setdata; no plan or branch yet; after frequency-weights lands): a multinomial sampler
  takes `$setData`, the new n x K counts giving the response and the number of rows free; about 200 engine lines (the
  whole-data replacement, `Chain::recoverTreeParameters` and `Chain::applyNewData`, over the K category forests and their
  saved draws, and `MultinomialForestCombiner`'s per-row state resized and re-pointed), 40 bridge, 20 R and 150 test lines.
  S2a: it changes where `refuseMultiForestMutation` (a shared refusal) refuses and replaces the holder's owned counts and
  trials, both of which S2a converts and moves; it should land before S2a starts, about half an hour of S2a's recount and
  conversion if so, a between-slice rebase and re-gate (about an hour) if it lands during S2a to S3. S2b: the multinomial
  route's `MultinomialRecord` borrows the counts from the holder, which setData replaces after creation, and a
  spec-created multinomial sampler's setData joins S2b's gates. S3: no flat entry; the facts re-read arm reads its row
  count. Recommended: land it after frequency-weights and before approximate-draws' S2, or at the latest before S2a.
- approximate-draws (dec-B583 to dec-B585, dec-B593; S1 built and accepted at e50e1145a, its tests/cpp density units only;
  S2 waits for frequency weights and an independent proof of its call 28's bound): dec-B593 rules its setting a method
  name and a separate tolerance. Its S2 adds their engine side, read from the control in the parse S2b moves; it lands
  first, so S2b carries both into the extension, with no 1.0 field (Calls made, 35). Its S2's close-call reader becomes a
  field S3 appends to the facts struct, never an entry (Calls made, 44). Its S3's real weights on logistic and the binomial
  widen what the build takes under FREQUENCY, with no field. Its S1 (the density, src/bartcore/pgdensity.hpp and
  ddouble.hpp, header-only and R-free) and S4 (the series) touch nothing here; the standalone build compiles them as they
  are. (Superseded 2026-12-17 by the approximate-draws bullet at the head of this section: that feature merges once,
  in either order with this plan; its close-call count, if ruled, is a field S3 adds (Calls made, 44).)
- Landings between this plan's slices: the DART split rule (dec-B605, TODO dart-split-rule) and k-move-pricing if its move
  wins (dec-B530) are engine work that may merge while S2a to S3 build; each costs this plan one rebase and re-gate between
  slices, below.
- multinomial-doors' C creation path stays post-release (dec-B160, dec-B575); this plan ships the shape it will append to and
  the R route it will expose.
- Frequency weights' dec-B580 (a 0 row's predictive draws NA on every family) asks nothing of the spec: the row is drawn and its
  draws set to NA after, so the stream holds, and the spec states only the weights and their reading.
- The sister re-verification at the freeze follows this arc (TODO), with stan4bart's sanitizer job dispatched against the final
  header (dec-A36).

Order, the release map's critical path with the work since placed: S-A, S-C, S-G and S-B (all landed by 2026-11-07); then
rchk-findings (landing next); state-basis-levels and small-rulings-1107 whenever each is ready (R and bridge-state only,
neither on the critical path); frequency weights S1 to S8 (S7's fix round, then its landing); the dec-B640 slice (after
frequency weights, ruled "its own slice after frequency-weights lands"; placed here, before approximate-draws' S2, so it
lands before S2a); approximate-draws S2 to S5 (its S1 accepted; S2 after frequency weights and the proof of its call 28);
then S2a, S2b and S3, with S4 right after the merge; then the approximate draws' defaults study, the freeze (the hash
re-baked, the sisters re-verified, stan4bart's sanitizers) and the release battery. That is the 2026-11-05 amendment's
recommended order (frequency weights before S2a); the other order's cost, 6 to 10 hours of re-targeting in frequency
weights and a second header change, is no longer in play. The header and its hash change once, with the final weights
reading, the approximate draws' settings in the extension, S-B's channels and the facts struct with its forest element.
(Superseded 2026-12-17 by the order at the head of this section: approximate-draws' S2 to S5 merge once, before or after
S2a to S3, and the header still changes once; its settings reach the extension in S2b or in its S5.)

What each rebase costs this plan:

- Before S2a, onto rchk-findings, state-basis-levels, small-rulings-1107, frequency weights, the dec-B640 slice and
  approximate-draws as each lands: the branch holds this plan only, so each is a docs rebase, minutes, any conflict in
  docs/plans/INDEX.md resolved by keeping both rows. No re-gate: nothing is built. The rebase onto 7e7edb526 (S-C, S-G and
  S-B landed) was such a rebase, with no conflict.
- At S2a's start, one recount on the base it then has: shared refusal lines, the R-only `Rf_error` lines, the
  `invalid_argument` sites, and the bridge regions frequency weights, rchk-findings, state-basis-levels and the dec-B640
  slice moved, about half an hour, counted in S2a.
- The features' own code, counted in the slices: frequency weights' twenty refusals and ~200 bridge lines, about an hour
  each in S2a and S2b; approximate-draws' two settings, about half an hour in S2b if that feature merged first (else
  in its S5); rchk-findings' protected parse, about
  half an hour in S2b and a quarter in S2a's gates; the dec-B640 slice's refusal and holder counts, about half an hour in
  S2a and half in S2b; S-B's run scratch and kIsSampled, landed and read, about half an hour in S3.
- If the dec-B640 slice or state-basis-levels slips into S2a to S3's build, it becomes a between-slice landing: the rebase
  and re-gate below, about an hour, and for dec-B640 the S2a conversion of its refusal done on the rebased tree.
- Between slices, each landing that touches src/ (the DART split rule, k-move-pricing, any fix round, and
  approximate-draws' merge if it comes during S2a to S3): one rebase and the re-gate below, about half an hour to an hour
  each; the ~5 hours of rebases count four such and the docs rebases.



The plan said "Nothing else touching src/ merges while S2a, S2b or S3 is in review". Restated so other features can land
between slices:

- Other features merge to main whenever they are ready, engine features serially as before; this branch, merged
  twice, absorbs them.
- The branch rebases onto main only between slices: never while a slice is in review (from the implementer's report through
  the reviewer's verdict on the fix round), and always before the next slice's implementer starts.
- After each rebase the slices already built are re-gated on the rebased tree, against the baselines the MANIFEST then names:
  the trio bitwise, the four snapshot files, tests/cpp and the full suite in one process; the R-loaded ASan run and rchk when
  the rebase touched the bridge; and, once S3 is built, the hash re-bake, header-compiles and test-capi.R when it touched dbarts.h, with
  S4's consumer runs repeated before the merge.
- A feature that rewrites what a slice in build rewrites (the creation parse, the shared refusals, the flat entry file,
  dbarts.h) merges before that slice starts or after its review ends; if it merges during the build, the slice rebases before
  its report.

This works because every gate here is neutral: a rebase is checked against the base it lands on, not a fixed one.

## Cost

S1, landed: about 910 lines written, 6,329 copied and 395 of reduced headers, none of them in the tarball. What is left on
2026-12-17 (the 2026-12-13 figures after the seventh critique, plus 25 lines and half an hour in S3 for the header-text
test and the linear-leaf arm): about 6,645 lines written here and ~190 in the two consumers; ~107 agent-hours
estimated (S2a ~16.5, S2b ~33.5, S3 ~43, S4 ~8, S5 ~1, rebases ~5), 160 to 215 by the record of plans here, S2b and S3
most of it. The critique's findings moved S2a down 0.5 and S2b, S3 and S4 up 0.5, 1.5 and 0.5. Against the sixth
amendment's ~103.5: S2a down ~5.5 (refusals thrown to the landed guards instead of wrapped at 136 lines, Calls made, 50;
the seed and call pins added); S3 up ~6 (dec-B902's statuses on every sampler entry and the during-run rule, the sweep
hook under the callback contract and capi-unwind-protect's arm, NOT_FINITE, the guard in the exported symbols, and
consumer.c and test-capi.R grown to 1,778 and 2,979 lines); S4 up ~0.5 (stan4bart's setSweepHook, setDrawCallback and
destroy, treatSens' setNumThreads and destroy). The facts struct is ~440 lines and 5.5 hours; the callback statuses and
words ~360 and 3.5.

| slice | state | lines written | agent-hours (was) |
|---|---|---|---|
| S1 | LANDED 2026-11-03 (dec-A260) | ~910 (+6,329 copied, 395 reduced) | builder ~3 (8 planned in all) |
| S2a | built, merged with S2b ahead of the header stage (dec-A653) | ~520 | ~16.5 (22.5) |
| S2b | built, its struct internal until S3 | ~1,830 | ~33.5 (33) |
| S3 | planned, with the facts struct, dec-B902's statuses, the hook, NOT_FINITE and the jump type | ~4,295 | ~43 (35) |
| S4 | planned, in stan4bart and treatSens | ~190 | ~8 (7) |
| S5 | planned, records | - | ~1 (1) |
| rebases | docs rebases before S2a, the recount, and between slices | - | ~5 (5) |

## Not verified

- The copy's bitwise match is measured on two hosts (arm64 macOS with R 4.6.2 and the x86 Linux box with R 4.6.1, dec-A260);
  other compilers and C libraries are gated only at the floor, and on a C library with C23's cospi R's qt can differ from the
  copy's at df within 1e-12 of 1 for p other than a quartile (prefix.h's note), which the engine's qt at 0.75 does not reach.
- What a failed run (OUT_OF_MEMORY, FAILED) and a failed sampleTreesFromPrior leave in the chains beyond "valid to read and
  destroy"; S3's tests pin what the table states, and the header promises no more than they show.
- That no other process-wide mutable state is on the predict path beyond the two channels named; a ThreadSanitizer arm in S3 is
  the check.
- Every bridge record S2b's extension must mirror: coefficient-prior-live adds no slot (its diff against main read), and
  forest-door's were read for `ForestSpec` and `forestSharers` only.
- Where the engine's sweep loop can carry a chain index and a callback value to the stop record without a cost per sweep; the
  ruling's "about 40 lines" is its estimate, not measured, read against latents-first's loop as landed, with S-A's guard and
  S-B's scratch (landed) beside it.
- The binomial response's engine form is frequency weights' plan (`trials` beside `y` under logistic); not built, and its flat
  setResponse on a binomial sampler is that plan's to settle.
- frequency weights' bridge changes (about 200 lines) are its plan's estimate, counted on its tip with S4 still building;
  S2a's implementer recounts the shared refusals' lines on the base it starts from.
- S-B, S-C and S-G are landed and their code read on main 7e7edb526; what S3 does with S-B's scratch under the worker
  catch is planned, not prototyped.
- multinomial-setdata, state-basis-levels and rchk-findings have landed (2026-12-13); their code where S2a and S2b meet it
  was read in the 2026-11-07 amendments from plans and branches, and on 2026-12-13 only through the shared validators'
  declarations and grep counts, not line by line.
- The forest element's stride writes by `memcpy`, a stride that is not a multiple of the element's alignment, and a
  32-bit platform's `sizeof(size_t)` of 4 (the first release's element size there) are designed, not probed.
- approximate-draws' setting names are its S5's to settle (dec-B593 rules only a method name and a separate tolerance),
  and whether dbarts.h reports the close-call count, with what the field holds, is the maintainer's call on that plan,
  not ruled on 2026-12-17 (the ledger searched for close-call and dbarts.h rulings through dec-B955); Calls made 35 and
  44 hold for any names whose zero means the default and any per-run field.
- approximate-draws' S2 was read at dd4736aba and its later commits to 42d944997 by `git diff` of the header, the flat
  file and the bridge only; it is still in build, so what S3 moves or fills is whatever that feature merges.
- test-mutations' effect on the flat setOffset and the chain view is read from its plan, not from code (not built).
- Which facts setters change beyond those the facts section names (kIsSampled through setLeafPrior and setModel, the saved
  sample count after a run): whether setModel can change `usesDart`, or a setter a tree count, was not traced through every
  setter (setForest and setVarianceForest refuse `n.trees` by name, read in their help); S3's re-read arms pin the ones
  named, and getInfo reads current values, each element's `numTrees` included, whichever change.
- S-A's settle is now pinned by its tests for the in-sweep allocation failure; what a FAILED run leaves beyond that is still
  "valid to read and destroy", as above.
- Whether the engine's several-forest chain takes DART, split probabilities and the k prior per forest; the sketch leaves them
  sampler-wide and the append refuses what the factory refuses.
- stan4bart's and treatSens' call sites were read on their main (6cdbe50) and master (cc2b99a) on 2026-12-13; their
  other branches may differ.
- CRAN's dbarts page, read 2026-12-13, lists stan4bart as the only package linking to dbarts; treatSens, ours, is off CRAN
  (dec-B501). Packages off CRAN that link it are not known.
- The thrown refusal's premise (Calls made, 50): that every R site that reaches a shared validator runs under
  `callRaisingExceptions` or a flat guard with no catch site or bracket between. The seventh critique read every
  `captureExceptions` site and ran two refusals (a .Call body, an `unwindProtect` body) at 0db6eb9cb: bare text, the R
  closure as the call, the seed unchanged. Not traced site by site here; S2a's recount table is the check.
- That generating each exported entry as the guard (Calls made, 51) costs nothing measurable per call: one thread-local
  read for the run check and one try block, against entries that each do far more work; not measured.
- non-finite-sweep-check landed (dec-A563, its S2 dec-A575) and the linear leaves' stop with it (dec-B949); on main the
  exception gained a `forest` field and the quantity `linearLeaves`. Its `CapturedError` fields and the flat run's raise
  were read at 924098f7b and, for the header and sweep_check.hpp, at 26fef62a9, not line by line in the bridge; S3
  follows what is on main at its start.
- That the run's snapshot of the facts covers every field getInfo writes, the per-forest elements included, so no read
  during a run touches chain state; the seventh critique traced the race on k (`kIsSampled` reading chain 0's forest
  calibration, written by chain 0's worker each sweep when k is sampled), and S3's ThreadSanitizer arm is the check.
- That `PendingJump`'s token can carry R's continuation through the R-free guard as `UnwindJump` carries it now, and that
  the guard's frame owns nothing when it resumes or emits a warning; designed, not prototyped (Calls made, 60).
- The sweep hook's call under `R_UnwindProtect` on an inline run costs one context per sweep; not measured, estimated
  against the draw callback's, which pays it now.

## Amendments of 2026-11-05

Brought up to date for S2a onward, on main 7937d252f; nothing was built or run beyond reads, recounts and the doc check.

| # | change | where it went |
|---|---|---|
| 1 | S1 landed on main (dec-A260): its as-built differences (four reduced headers, the 36,093-point grid, misc's relocatable Makefile, `r-math-symbols` and `standalone-config`, the configure fix), its gates, and what S2a starts from | Status; front block; Summary; Context (touchpoints, build, tests/cpp); Build-time math, As built; RNG class; Slices, S1; Cost; Not verified |
| 2 | Mutant 1's premise corrected: the engine's pnorm feeds only probit's and aft's log-likelihood channel, not their draws; S1's four mutants recorded as run with their killers | Mutants, 1 to 4 |
| 3 | The seventh math name for frequency weights' `lchoose`: one file, choose.c, with S1's review's recipe and grid | Build-time math, A seventh name; Interaction, frequency-weights |
| 4 | coefficient-prior-live (dec-A261): its bridge entry, chain and facade methods and R door placed; no shared refusal call and no record slot added; the forest-records gap closed | Context; Interaction; S2a; S2b; Calls made, 1; Not verified |
| 5 | `refuseCountOverCap` counted as a seventeenth shared refusal, returning a value in S2a; the shared refusals recounted at 74 bridge lines and 12 flat (the old "about 60" low), R-only `Rf_error` lines at 416, `invalid_argument` sites at eleven | Context; S2a; Calls made, 36; Mutants, 33 |
| 6 | hurdle-completion (dec-A262): R only, touches nothing here; its pins join the suite | Interaction; S2a gates |
| 7 | latents-first: the state region S2a inherits trimmed, nothing for S2b but the re-recorded baselines, and for S3 the sweep loop, facade and sampler removals, tests/cpp files, and the header's getLatents and interrupt sentences carried into the status form | Interaction; S2a; S2b; S3; The header diff, prose; front block, rng; Not verified |
| 8 | frequency-weights: `trials` joins the spec (52 fields) read under LOGISTIC only and refused elsewhere; the weights check is its resolution table, the interim FREQUENCY clause only for the other order; its lifted refusals converted as it leaves them; consumer.c's binomial and frequency arms; the flat setResponse on a binomial sampler mapped to the support row | The specification; Forward compatibility, invariant 6 and the 1.0 refusals; Refusals; S2a; S2b; S3; Calls made, 37; Mutants, 31 and 32; Interaction |
| 9 | approximate-draws: its latent sampler setting gets no 1.0 field, its zero the default rule, carried in the extension until a binding asks; its real weights widen the build's check, not the spec | The specification; Calls made, 35; S2b; Interaction; Not verified |
| 10 | Order: frequency weights before S2a to S3 recommended, with the costs of each order and a stacked variant; "nothing else touching src/ merges while a slice is in review" restated as rebases between slices with re-gates | Interaction, Order and the restated constraint; front block, window; Summary |
| 11 | Re-estimated: ~5,550 lines and ~91 agent-hours left (135 to 180), was ~93 in all with S1 | front block, budget; Slices; Cost; Summary |
| 12 | The retired `misc_printf` cite (S1 deleted its header) dropped | Context |

## Amendments of 2026-11-07

Rebased onto main f79874ea8 and brought up to date for dec-B615 and the work landed or in flight since 7937d252f; nothing was
built or run beyond reads, recounts and the doc check.

| # | change | where it went |
|---|---|---|
| 1 | dec-B615: `dbarts_sampler_info`, led by its size, with `DBARTS_SAMPLER_INFO_INIT`, `dbarts_sampler_info_init` and `dbarts_sampler_getInfo` returning a status; its fields and their order, `usesVarianceForest` (dec-B601) and `usesStudentResidual` as fields of their own, growth only at the end, current values on every read | front block; Summary; Goal; Statuses; The sampler's facts; The header diff; Ruled, 1 and 8; Calls made, 38 to 42 |
| 2 | The eleven one-fact entries removed in S3, no compatibility owed (0.9-34 had no such header); the hash re-baked with the info fold; stale stan4bart binaries fail at symbol lookup | The sampler's facts; The header diff, list, hash and development binaries; S3 |
| 3 | Open call 8: how the struct carries each forest's tree count, (a) recommended, a caller array and its length | Summary; Open calls, 8; The sampler's facts |
| 4 | The facts' tests (every field, tree counts, re-reads, size refusals, the short-struct sentinel) and mutants 34 to 39 | S3; Mutants, 34 to 39 |
| 5 | Consumers: stan4bart's eleven calls become one getInfo per function, treatSens unchanged in this | Context; S4 |
| 6 | S-B's handover: no facts entry, the sigma sentence naming no accessor, kIsSampled's current value, the run's callback scratch and stride fields, the cut-grid refusals R-only | Interaction, S-B; The sigma getter; S3 |
| 7 | S-A (dec-A266): run re-entry's `std::logic_error` mapped to INVALID_ARGUMENT, the stopped and failed run rows as S-A pins them, the settled tree in sampleTreesFromPrior, its state and sweep-closure refusals moved as is | Context, exception types; Statuses; The draw callback; Calls made, 43; Mutants, 40; Interaction; S2a; S3 |
| 8 | S-D (dec-A264): the variance calibration refusal repeated in the build stage's own words; S-F (dec-A265) and docs-10 R only; the plan's new prose names the caller | Refusals; S2b; Mutants, 41; Interaction |
| 9 | coefficient-prior-live, hurdle-completion and latents-first recorded as landed | Interaction; Summary |
| 10 | S-C, S-G and frequency weights' built slices placed; shared refusals recounted (17 on main, 20 on frequency weights' tip), R-only lines 421 on main; the binomial swap's UNSUPPORTED row settled by its call 37 | Context; Interaction; S2a; S3; Calls made, 36; Not verified |
| 11 | approximate-draws under dec-B593: method and tolerance carried in S2b's extension, no 1.0 field; its close-call count a later facts field | Calls made, 35 and 44; S2b; Interaction; Not verified |
| 12 | Order restated as the release map's, the 2026-11-05 options retired; each rebase's cost named | Interaction, Order; front block, window; Summary |
| 13 | Re-estimated: ~5,920 lines and ~99.5 agent-hours left (150 to 200), was ~91 | front block, budget; Slices; Cost; Summary |
| 14 | Not verified updated: S-B unbuilt, setters that change a fact, approximate-draws' names, S-A's settle | Not verified |
| 15 | S5 closes TODO capi-sampler-info | S5 |

## Amendments of 2026-11-07, second

Rebased onto main 7e7edb526 (from f79874ea8, no conflict) and brought up to date for dec-B639, the landings of S-C, S-G and
S-B, and the work in flight; nothing was built or run beyond reads, recounts by grep and the doc check.

| # | change | where it went |
|---|---|---|
| 1 | dec-B639 rules open call 8 as (d), not the (a) recommended: Open call 8 moves to Ruled with the maintainer's words; no call is open | Ruled, 9; Open calls; Status; Summary |
| 2 | The per-forest element `dbarts_forest_info` (one field, `numTrees`, `dbarts_forest_spec`'s first), `DBARTS_FOREST_INFO_INIT`, and the parent's `forestsLength`, `forestStride` and `forests` in place of `treeCounts` and `treeCountsLength`; the stride rule (checks before writes, `memcpy` per field within the stride, nothing past it, elements past `numForests` left), the stride refusals, the INIT setting the stride and the function not | The sampler's facts; Statuses, getInfo row; Refusals; The header diff, types and prose; S3 |
| 3 | The element designed beside the sketched creation element: shared names, types and meanings, appends mirroring it, zero meaning absent per element | Forward compatibility, the reported side and the element paragraph; The sampler's facts |
| 4 | The hash folds the element by field count and offsets, the INIT macros unfolded; the token re-baked once as before | The sampler's facts, hash; The header diff, hash |
| 5 | Calls made 45 to 49: the names, the caller fields' order, the INIT and the init function on the stride, no element init function, `memcpy` writes and the stride checked only where an element is written | Calls made |
| 6 | Tests: a short array, a long array, a larger stride, an older element size through the `spec-append` target's test field, NULL and zero-length arrays, the stride refusals, the init function's zeroed stride | S3 tests; Forward compatibility, the gate |
| 7 | Mutants 37 rewritten and 42 to 46 added for the element; 47 for rchk's balance under S2a | Mutants |
| 8 | stan4bart's port: printTrees' `dbarts_sampler_numTrees(fit, 0)` becomes an array of one element read through getInfo; its call sites re-read at 98db852 | S4; Context, consumers; Not verified |
| 9 | S-C (dec-A269) recorded as landed: engine and facade virtual, the bridge entry's two R-only lines and its poll, the poll's five sites, thirteen `invalid_argument` sites | Context; Interaction, S-C; S2a; S2b; S3 |
| 10 | S-G (dec-A267) recorded as landed: R only, the re-recorded baselines | Interaction, S-G; front block, rng; S2b |
| 11 | S-B (dec-A270) recorded as landed and done: what it built, what it hands S3 (the facts, the flat run's scratch and k rule, the stop record's place, consumer.c's 50 calls and recording arms, no "host" left) and S2a (the setCutPoints refusal) | Interaction, S-B; The sigma getter; The sampler's facts; The header diff, prose; S2a; S3; S5 |
| 12 | Recount at 7e7edb526 by a wider grep: shared-refusal lines 90 and 20, unmoved since f79874ea8, 108 and 21 on frequency weights' tip; three R-only `Rf_error` lines added | Context; S2a |
| 13 | rchk-findings placed: its protected parse functions inherited by S2a and S2b, rchk added to every slice's gates and to the rebase re-gate | Interaction; S2a; S2b; Tests and gates; Order |
| 14 | frequency-weights since 831e0f434: dec-B628's binomial setData, dec-B632's nbinom counts reading under every creation (the build's NBINOM rule, no creation record), S7 gate-only and S8 records | Interaction, frequency-weights; S2a; S2b; S3 |
| 15 | state-basis-levels (dec-B647), small-rulings-1107 and the dec-B640 slice placed, each slice's overlap and each rebase's cost named; dec-B640 recommended before S2a | Interaction; S2a; S2b; S3; Order |
| 16 | approximate-draws: S1 accepted, header-only and R-free, S2 waiting on frequency weights and its call 28's proof | Interaction, approximate-draws |
| 17 | Order restated: rchk-findings, then frequency weights, the dec-B640 slice, approximate-draws, then S2a to S3, the R-only work any time | Interaction, Order; front block, window; Summary |
| 18 | Re-estimated: ~6,120 lines and ~103.5 agent-hours left (155 to 205), was ~99.5 | front block, budget; Slices; Cost; Summary |
| 19 | S5 also closes TODO host-wording-sweep if still open | S5 |
| 20 | Not verified updated: S-B, S-C and S-G landed, the dec-B640 slice unplanned, state-basis-levels' record, rchk's CI, the element's stride writes | Not verified |

## Amendments of 2026-12-13

The branch rebased onto main 0db6eb9cb (the plan and INDEX only; the root TODO, now a pointer to the board, taken from main).
What changed, against the sixth amendment:

| where | change | why |
|---|---|---|
| Status, Summary, window, budget | the order, the totals, eight calls a C caller sees taken by recommendation | landings since 7e7edb526; dec-B902 |
| Context | the header as main leaves it; the guards; the consumers' calls as read today; the CRAN reverse links | threaded-chains, level-shift-capi, compiled fit callback, dec-A426, dec-B787 |
| Refusals inside the shared code, S2a | refusals thrown to the landed guards; the catch sites audited; seed and call pins | dec-A426, dec-B787; Calls made, 50 |
| Statuses | NOT_FINITE; every sampler entry a status; the chain view typed; message prefix and counting rule | dec-B902, dec-B920, dec-B931, non-finite-sweep-check; Calls made, 53, 55, 56, 58 |
| The guard, During a run, The non-finite sweep (new) | the guard in the exported entries; getInfo the one read during a run; the misuse record retired | dec-B787, dec-B902; Calls made, 51, 52 |
| The draw callback | the sweep hook under the same contract; its inline R error unwinds | threaded-chains; capi-unwind-protect; Calls made, 54, 57 |
| The sampler's facts | getInfo during a run; no latent kind; family growth sentence | dec-B902, dec-B768 |
| The header diff | rewritten from main's list; status words; ABI events and rebuild order (new) | main's header; the capi-sampler-info item |
| S3, S4 | added steps and tests; the ports re-read from today's consumers | as above |
| Mutants | 5, 6, 33 and 47 revised; 48 to 54 added | the thrown refusal and S3's additions |
| Interaction, Cost, Not verified | standing on 2026-12-13; costs by slice; new open premises | as above |

The capi-sampler-info item's pieces and where each is: one facts struct led by `structSize` (S3, [The sampler's
facts](#the-samplers-facts-dec-b615)); per-forest facts at a stated element size (S3, dec-B639's stride); the one-fact entries
removed (S3, [The header diff](#the-header-diff)); stan4bart's calls moved in the same landing (S4, merged right after);
status returns on every entry (S3, dec-B902). The host-neutral item's owed pieces: R-free engine below the bridge (S1 landed,
S2a's split); a plain-C creation (S2b, S3); statuses in place of R errors (S3); the standalone build and its consumer (S3's
`standalone-consumer`); the records (S5).

Revised the same day after the seventh blind critique (sound with changes; eleven findings, all taken):

| finding | how it closed |
|---|---|
| 1, high: the R-free guard cannot resume an R jump | `PendingJump`, an opaque R-free exception the guard catches first, resumed after its try block by the build unit's `resumeJump`; the run's warnings emitted after the try block; Calls made 60, call 51 revised; mutant 55 |
| 2, high: getInfo during a threaded run races chain 0's k | getInfo answers from a snapshot taken on the calling thread before the workers start; the holder's count record and call 52's alternative (c) dropped (the store's count moves only after the join); a ThreadSanitizer arm; mutant 49 revised |
| 3: two in-tree consumers missed | level-shift-exact.R and capi/throwing.cpp ported in S3, exact-gates `quick` in S3's gates, the implementer's grep recount; mutant 57 |
| 4: S2a's checks target empty sets | S2a's audit is a recount table; S2b's `createSamplerOrRaise` raises a refusal bare and the build-stage refusals are shown unreachable from R or run before `createChainRngs` (Calls made 63); bridge-rng-brackets and dec-B792 in Interaction; mutants 5, 6 and 33 revised |
| 5: logistic-family S0 not placed | the order is nfsc, then S0, then S2a (Calls made 62); S4 recounts stan4bart at its start; nfsc-plan re-read at defbad17c |
| 6: a stale consumer binary described narrowly | a stale treatSens swallows interrupts and failures and can read unwritten results; both consumers built from source in S4 and revdep-smoke |
| 7: destroy from a finalizer | stan4bart's `~Sampler()` destroy tests the status and never raises; `raiseChainFailure`'s fall-through to `DBARTS_R_CHECK` stated |
| 8: stub resolution on workers | consumer.c resolves every entry on the main thread before the during-run arms; the header's during-run paragraph restates the stub rule |
| 9: per-entry facts implicit | the `entryKind<Name>` trait (Calls made 61); mutant 56 |
| 10: call 56 amends R7 | R7's amendment in S3's docs; the header says a caller converting indices validates them itself |
| 11: treatSens runs three times | corrected |

## Amendments of 2026-12-17

Docs only, on the branch at 9ecb6d505 (not rebased; main is 26fef62a9). What the 2026-12-13 close-out owed the plan (its
board item's follow-ups; scratch/close-out-2026-12-13/follow-ups, items 6, 7 and 15), each premise re-read on
2026-12-17, and the rulings since 9ecb6d505 that touch it. Nothing was built or run beyond reads, diffs and ledger
searches.

| # | change | where it went |
|---|---|---|
| 1 | Call 52's ratified header sentence, word for word (dec-A564, "(a)"): "During a run, numSavedSamples counts the draws stored before the run; the run's draws are counted once it returns."; the DURING A RUN paragraph's sentence count corrected to five | During a run; The sampler's facts, during a run; The header diff, prose; Ruled, 15; Calls made, 52; S3 |
| 2 | Call 56's ratified header sentence, word for word (dec-A564, "(a) but keep the message simple"): "Run-end messages count chains and sweeps from 1; indices count from 0.", in `dbarts_lastErrorMessage`'s block, in place of the longer index advice | Statuses, the message; The header diff, prose; Ruled, 15; Calls made, 56 and 66; S3 |
| 3 | Calls 51 to 58 settled at the close-out (two ratified, six kept); Open calls rewritten | Open calls; Summary; Status |
| 4 | Calls made 35 both ways: this plan first, S2b carries nothing and approximate-draws' S5 appends the method and the tolerance; that feature first, as written | Calls made, 35; S2b; Interaction; Cost (rebases) |
| 5 | The interaction with approximate-draws made to agree with Calls made 44, which stands as the rule: no reader entry in either order; the field, if ruled before S3, S3's; S2a's marks set in the engine (setCutPoints, the chain view's setOffset and the level move among them); S1 landed (5360145, dec-A561), S2a final, S2 in build; the stale "54 commits" and "S1 built" gone | Interaction, approximate-draws (new bullet; the 2026-11-07 bullet marked superseded); Calls made, 44 |
| 6 | The close-call field in S3, both ways (zeros that approximate-draws' S2 fills, or filled from the count); not ruled on 2026-12-17, so not added unless ruled by S3's start | S3, added 2026-12-17; The header diff, types; ABI events, 4; Open calls; Not verified |
| 7 | approximate-draws' flat close-call warning (on approximate-draws-s2, not main) on the warning routing, both ways | Statuses; The guard, step 3; Calls made, 14; S3; The header diff, prose |
| 8 | The order: non-finite-sweep-check and logistic-family S0 landed; S2a does not wait for approximate-draws' merge, which comes before S2b only if that feature finishes first; the 2026-11-07 order marked superseded; the cost table's S2a row | front block, window; Summary; Interaction, Order; Calls made, 65; Cost |
| 9 | dec-B949 (with dec-B955): the linear leaves' stop is NOT_FINITE; its words widened, for the maintainer | Statuses; The header diff; Ruled, 16; Calls made, 53 and 64; Open calls; S3; Mutants, 58 |
| 10 | dec-B942 (test-mutations): an at() test offset follows the flat setOffset and a hook's writes; placed, read from its plan | Interaction, test-mutations; Not verified |
| 11 | dec-B952 (rescaleTrees, landed dec-A576): a move setting in the extension, 0 the default | Calls made, 67; S2b; Interaction |
| 12 | Main's header since 0db6eb9cb: comments only (nfsc, logistic-family S0, dec-B949); approximate-draws-s2 adds one comment paragraph | The header diff; ABI events, 1 to 4 |
| 13 | A reviewer check of the two ratified sentences | Mutants, 59 |

Premises read for it: `git diff main...approximate-draws-s2 -- inst/include src/R_interface* src/C_interface.cpp` (one
comment paragraph in dbarts.h; `raiseCloseCallWarning` and `closeCallsWarned` on the flat run; four R-only bridge
entries; no entry and no struct field); the same against approximate-draws-2 (no change in those paths; its marks in
`Chain` and the sampler); `git merge-base --is-ancestor 5360145 main`; `git diff 0db6eb9cb main --
inst/include/dbarts/dbarts.h` (every changed line a `///` comment); the ledger from dec-B936 to dec-B955 and the searches
"close call", "close-call", "dbarts.h", "flat C", "C API", "facts struct" and "host-neutral" (no ruling on the
close-call field); scratch/close-out-2026-12-13/rulings.md, ratifications 2 and 7.

Revised the same day after the eighth blind critique (scratch/hne-crit8/report.md, READY AFTER FIXES; eight findings,
all taken):

| finding | how it closed |
|---|---|
| 1: call 64's deadline unstated | the words are folded into the token (`DBARTS_STATUS_TEXT`, `dbarts_apiToken`), so the maintainer rules before S3 builds the header, at a sitting he opens (dec-B956); renaming the status added as an alternative; call 53's words restored, "revised by call 64, pending"; the message drafted at scratch/hne-amend8/decisions/c64.md |
| 2: the linear-leaf arm's fixture | a `dbarts()` logistic sampler at an offset of 1e14 with linear leaves on a two-value column (stopped at sweep 28 in a rerun on main); a fixed small k does not stop a `dbarts()` sampler |
| 3: the close-call field | a late ruling is an append no consumer rebuilds for (token re-baked; minor bump after 1.0-0); per-run counts taken before and after the run; element type `double*` (Calls made, 69); the superseded bullet's "not the facts struct" corrected |
| 4: the Summary misstated who saw calls 51 to 58 | Summary and Open calls say the maintainer saw and ratified 52 and 56, and the other six were kept by the lenses |
| 5: S3's sums | the conditional work at most 35 lines and 0.75 hour, outside the totals; the header-text test and the linear-leaf arm, 25 lines and 0.5 hour, added: S3 ~4,295 and ~43, the total ~6,645 and ~107 |
| 6: where call 52's sentence goes | in `numSavedSamples`' comment, DURING A RUN pointing to it (Calls made, 68) |
| 7: mutant 59 could not fail | a test-capi.R arm reads the installed header and finds each ratified sentence once (a probe of the reading on main's header found a two-line sentence once); mutant 59 now names it |
| 8: the branches moved | approximate-draws-s2 at 42d944997: header and flat file unchanged, `attachCloseCalls` fixed, four R-only bridge entries, 64-bit counts; the Not verified bullet and The non-finite sweep's opening updated |

## Landing note

The engine is free of R below the bridge, and the flat header creates a sampler and returns a status from every entry that
takes one.

| slice | on main | calls |
|---|---|---|
| S1, build-time math and printing | 2026-11-03 | dec-A260 |
| S2a and S2b, refusals and the plain-C description | 2026-12-22, commits 0022bfc90 to 4f3010500, merged ahead of the header stage | dec-A653 |
| S3, the header stage | 2026-12-23, commits 8f57ab57c to e6207e946, pull request 159 | dec-A661 |
| S4, the consumer ports | 2026-12-23, treatSens pull request 16 (2c895c4) and stan4bart pull request 35 (e8ca4ea) | dec-A666 |

- The review of S3 found a link failure on Windows and a C++ exception that could leave `dbarts_sampler_run`; both were
  mended before the merge.
- stan4bart's bitwise-draws job is turned off by a label on its pull request, since the old package does not compile on
  the new header; its comparison was run by hand and is equal (dec-A666).
- Built after the header stage, in pull request 166 (2c013144d to 457ea4fb1; dec-A667): the C setter for the test
  offset, `dbarts_sampler_setTestOffset`, which dec-B975 rules, one value a test row, unsupported on a sampler of
  several forests; and a finite upper limit on a double in src/rc/bounds.c, with a test of each kind of bound.
  stan4bart and treatSens need a rebuild for the hash and no source change; their copies of
  bounds.c take the same mend in their own pull requests, 37 and 17.
- After it (dec-A673), two rulings of the maintainer of 2026-12-23. A test row's offset may be infinite from C as from R,
  at creation, in `dbarts_sampler_setTestOffset` and in `dbarts_sampler_predict`; a NaN, a training row's infinite offset
  and a multinomial predict's are refused. And the stubs do not ask for a look at `dbarts_sampler_destroy`'s status, one
  exception named in the header ([`DBARTS_IGNORABLE_dbarts_sampler_destroy`](../../inst/include/dbarts/dbarts.h)). Neither
  moves the hash.
- Records: the board's items, python-bindings.md's Context, the feature matrix's flat column and NEWS's C API section.
