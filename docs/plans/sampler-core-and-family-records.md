# sampler-core-and-family-records: one constant record per kind of response, and a sampler interface of a core plus a queried capability object

Status: PLANNED 2026-11-10; refreshed 2026-12-22 on main b9b4c0b54 for dec-B1006, which puts both parts before the
C header's creation stage and before 1.0-0. SC1 is on main ([Landing note: SC1](#landing-note-sc1)); SC2 and SC3 are
built on one branch, not merged ([Landing note: SC2](#landing-note-sc2), [Landing note: SC3](#landing-note-sc3)). Board
items family-fact-records (dec-B767) and
sampler-core-and-capabilities (dec-B763). The first version's SC0, a fix of aft's leaf rows, is gone: main has it
([SC0 is on main](#sc0-is-on-main)). Where each slice stands among the engine rework's and the header's:
[Order](engine-abstractions.md#order) in engine-abstractions.md. Amended 2026-12-27: gp leaves are out of the package
(dec-B1098), so `LengthscaleControl` and the gp fixture below are no part of what is still to merge.

agent: opus implementer, one per slice; opus reviewer running the mutants below, effort high.
rng: NEUTRAL: no draw, default, message or fit object moves; the equivalence trio is bitwise.
window: SC1's engine half now, on main; its bridge half, SC2 and SC3 after the bridge half of host-neutral-engine (its
S2a and S2b), before its S3, the header stage. dbarts.h does not change; its hash does not move.
budget: ~1,650 lines written, ~1,900 removed; planned at ~35 agent-hours over three slices, reviews and gates included,
and expected to take 12 to 18 ([Cost](#cost)).

## Summary for the maintainer

Today a sampler's kind of response is tested by name 137 times in the engine and the R and C bridge (129 in
November), and several of those tests ("gaussian or aft") stand for three different facts. The bridge's rework,
finished on the header's branch, has 30 more. After this work each of the eight kinds (gaussian, Student-t, probit,
logistic, aft, ordinal, negative binomial, multinomial) states its fixed facts once, in a constant record written
beside its class, and a table gathers the eight so the build fails when one is missing. The engine, the factories and
the bridge read the record: of the 167 tests, 99 become reads of a named fact, 51 remain in switches that list every
kind because their arms really differ (building the object, R's wording, or R's defaults), 16 parse what the user
asked for, and 1 is family behavior kept as it is.

Then the class the bridge holds shrinks. Its 94 functions, 11 more than in November, become a core of 74 that every
sampler answers, plus ten small interfaces for what only some samplers have (a residual scale to set, a variance
forest, a basis, a count matrix, ...). The bridge asks a sampler for its capability object and gets each interface or
nothing; having the interface is the capability, so through that object the bridge's check and the engine's answer
cannot disagree. The forwarding class, which repeats every call and the default arguments of 12 functions, is
deleted. The records land on their own; the fold and the shrink land together, once.

Nothing a user or a package linking to dbarts.h sees changes, and no draw moves. The engine rework makes no part of
either ruling unnecessary and changes the shape of neither
([What the engine rework changes here](#what-the-engine-rework-changes-here)).

## Goal

After the three slices land:

- `ResponseKind` names eight kinds; each response class carries one `constexpr` record of its fixed facts beside its
  code, gathered into one table whose static checks fail the build when a kind lacks a row, a row sits at the wrong
  index, or a row contradicts its class (its flags and its augmentation in contradiction).
- The engine, the factories and the bridge read the record wherever they now test a family's name for a fact; the
  remaining switches over the kind list every enumerator with no default arm. The engine's multinomial path no
  longer calls itself logistic, and no test of a Student-t sampler passes through "gaussian".
- `Sampler<L, ResidT>` is the final implementation of `SamplerBase`; `SamplerFacade` and `makeIngestingFacade` are
  gone; no virtual function carries a default argument.
- `SamplerBase` is a core plus one query, `capabilities()`, whose answer holds a typed pointer for each optional
  function set, null where the sampler has none. Presence is fixed for the sampler's life.
- A tests/cpp check proves each class's virtual answers match its row; a second proves each fixture's capability
  object matches its record and shape; a third pins, through `Sampler`, each returned refusal that a facet's
  absence now also covers.

## Context

- Rulings: dec-B763 (option (b), the generics memo's shape, "Oh, wait, do (b)"); dec-B767 (option (a), "OK, let's do
  it then"); dec-B768 (no latent-kind field in the C facts struct at 1.0); dec-B615 and dec-B639 (the facts struct,
  built in host-neutral S3); dec-B92 (leaf compile-time, family run-time; the axes doubted, not rebuilt); dec-B85 (the
  host-neutral work precedes 1.0); dec-B764 (chain-split's acceptance bar); dec-B1006 (both before
  the header's creation stage and 1.0-0). Board items family-fact-records, sampler-core-and-capabilities,
  capi-sampler-info, chain-split.
- The memo: [4. How the current shape lines up](../design/engine-generics-review.md#4-how-the-current-shape-lines-up),
  "shrinking that class to a common core plus a queried capability object touches no sampling code at all".
- The boundary before SC2: [`SamplerBase`](../../src/bartcore/facade.hpp), retired: [`SamplerFacade`](../../src/bartcore/facade.hpp),
  [`SamplerShape`](../../src/bartcore/facade.hpp), retired: [`makeIngestingFacade`](../../src/bartcore/facade.hpp); its
  conformance gate `runFacadeTests` (test_facade.cpp, since deleted) and
  retired: [`checkShapeMatchesImpl`](../../tests/cpp/test_shape.cpp). The bridge fetches `shape()` at 118 sites (93 in
  R_interface_bartcore.cpp, 25 in C_interface.cpp; 107 in November); it reads the presence fields SC3 moves at 31 places
  (29), and calls the 20 functions SC3 moves at 26 (25). tests/cpp compiles the samplers once, in engine.cpp, whose
  explicit instantiations name `SamplerFacade`.
- The facts today: [`ResponseFamily`](../../src/bartcore/model.hpp) has six values for eight `final` classes under
  [`ResponseModel`](../../src/bartcore/model.hpp). [`TResponse`](../../src/bartcore/model.hpp) is built from the
  gaussian family plus a finite residual df; [`MultinomialResponse`](../../src/bartcore/model.hpp) is built under
  `ResponseFamily::logistic` "and family() is not read on this path". Class facts were virtual queries before SC1
  (`supportsActiveRows`, true in all eight classes and false only in the base; `workingWeightsVaryPerSweep`;
  [`carriesOrdinalThresholds`](../../src/bartcore/model.hpp);
  [`scaleLatents`](../../src/bartcore/model.hpp), whose refusing default no caller reaches), and four unit-scale
  classes repeat the same four overrides (`initialSigma`, `fitScale`, `fitShift`, `sigmaScale` returning 1, 1, 0, 1).
- Every name test, recounted 2026-12-22 by function: [Appendix: the name tests](#appendix-the-name-tests). November's,
  line by line on main 0580ff13a: scratch/plan-core/name-tests.md.
- What landed since November and bears: the collapsed logistic move (its test was counted then); per-row latent marks,
  the Polya-Gamma draw rule and [`holdsPolyaGammaLatents`](../../src/bartcore/chain.hpp); the shared level move
  ([`sharedLevelShiftApplies`](../../src/bartcore/chain.hpp), 3 tests); the multinomial `$setData` (dec-A541), so a
  multinomial sampler now reaches setData's family sites and is told apart there by a counts test beside the logistic
  one; masked creation (4e7e429dd, 1 test and SC0's fix); tests/cpp's shared engine.cpp. rowpass.hpp reads no family.
- host-neutral-engine's S2a and S2b are built and reviewed on its branch (tip df6933131, base d26ebec1e; dec-A618). They
  move nine of the bridge's name-testing functions out of R_interface_bartcore.cpp, seven to src/bridge_core.cpp and two
  to src/sampler_build.cpp, and add a build stage whose own functions test the family 27 times. A trial merge of the
  branch and main (`git merge-tree`, 2026-12-22) conflicts in three files, six hunks in the two bridge ones where main
  edited what the branch moved; five functions changed on both sides.
- 0.9-34, run (scratch/famtraits/probe-cpp-09.R against scratch/libs/old-ecosystem, rerun 2026-11-10): a probit
  sampler accepted `setControl` with `binary = FALSE`, still read binary afterward and kept sigma at 1, 1, 1. The
  family was fixed at creation in practice; a record of facts fixed at creation is no regression. 0.9-34 had no
  type-erased boundary and no C header of this shape, and neither aft nor linear leaves (run: its namespace holds
  neither).

### SC0 is on main

November's probe, rerun 2026-12-22 on a shipped-mode library whose src/ and R/ equal main 5e5fab549
(scratch/sampler-core-refresh/sc0-probe.R, sc0-output.txt): 200 rows, a linear leaf on x1, a creation mask keeping
rows 1 to 100, which hold one response value. aft now reads its leaf's center and scale from all 200 rows (5.194,
5.169, gaussian's numbers; 0.493, 0.280 in November), `standardization.all.rows` is TRUE, and it gives gaussian's
warning. 4e7e429dd fixed it: [`withResponseFallback`](../../src/bartcore/sampler.hpp) counts aft among the kinds whose
response has a range, and R's creation warning reads aft with gaussian and nbinom. test_sampler.cpp ("an aft mask
keeping one response value reads every row"), test-new-fit-calibration.R and test-leaf-standardization-rows.R hold it.
So the fallback follows `units` in all eight rows and SC1 writes no exception.

## Constraints

- Draws identical, bit for bit, in every slice. The latent-scale anchor, the forest sd unit and the basis-scale
  expressions move verbatim: a record stores an enumerator, never a precomputed constant (the logistic anchor stays
  `std::numbers::pi / std::sqrt(3.0)` at its reader; the bridge's logistic leaf scale stays
  `std::numbers::pi * std::sqrt(3.0)`).
- Messages identical: every tinytest message pin unchanged, the order of the bridge's refusal cascades
  included.
- The record is internal. It never appears in dbarts.h (its rows would become ABI); the `latent` column is the
  engine's and is not published (dec-B768). dbarts.h is untouched and `tools/check-api-hash.sh` passes with
  `DBARTS_C_API_HASH` unchanged.
- The engine stays R-agnostic: the record holds no R wording; the bridge keeps its words and keys them by kind.
- Out of scope: the R layer's own "gaussian or aft" tests (R/generics.R, R/spec.R, R/bart.R), which could read the
  record through an internal call (the ruling names the engine, the bridge and the factories; an agent left them out,
  and they have no date); the forest couplings' base class [`ForestCombiner`](../../src/bartcore/combiner.hpp) and its
  capability virtuals (chain-split's territory, below); the factory's half-built-sampler and shared-tail findings of the
  C++ review's slice 5 (not ruled); the header text on family growth, which is host-neutral S3's (board item
  capi-sampler-info); R's per-family defaults (the default node scale), which stay with R and its bridge, as
  host-neutral's "What stays with R" has it.

## Design

### The record

```cpp
enum class ResponseKind : std::uint8_t {
  gaussian, studentT, probit, logistic, aft, ordinal, nbinom, multinomial
};
struct ResponseFacts {
  ResponseKind kind;
  bool hasResidualScale;         // a free residual scale (drawn or held is a setting)
  bool precisionChannelFree;     // the per-row precision channel is free for a variance forest
  bool carriesCensoring;         // a per-row event status (aft)
  bool takesTrials;              // a binomial response's trials may be given (logistic)
  bool carriesResidualDf;        // the global blocks: Student-t's nu,
  bool carriesShape;             //   negative binomial's r,
  bool carriesOrdinalThresholds; //   ordinal's cutpoints
  bool admittedByAmplitudeCoupling;
  bool admitsSinglePrecision;    // the fp32 running residual
  bool rescalesLatents;          // the probit rescaling step applies
  bool scoresScaledFits;         // the collapsed scale move applies
  bool takesSharedLevelShift;    // its rows read forest and offset only through their sum
  ResponseUnits units;           // none, range, countShift
  LatentScale latentScale;       // fromResponse, standardNormal, logisticDistribution, notStated
  Augmentation latent;           // none, truncatedNormal, polyaGamma, gammaMixture
  WeightsMeaning weights;        // precisionOrFrequency, membership, counts, none
  ResponseSupport support;       // real, binary, categoryIndex, count, categoryCounts
};
```

The names are the implementer's to refine; the columns are the facts the three expert reviews named plus those the
sites below read. Each class declares its row as a `static constexpr ResponseFacts` member beside its code, and
that is the one statement of each fact. The table is built from the eight members, and
`responseFacts(ResponseKind)` reads it for code that has no object (the factories, the bridge). No virtual returns the
row: the chain knows its kind when it builds the response and holds a pointer to the row, `facts_`, and a sweep reads
every fact through that pointer, never through `response_`. The table's static checks are: one row per kind; row i holds
kind i; `rescalesLatents` only where `latent` is truncatedNormal and `scoresScaledFits` only where it is polyaGamma; and
the model invariants `carriesResidualDf` implies `latent == gammaMixture`, `precisionChannelFree` implies that `latent`
is none or truncatedNormal, `hasResidualScale` implies `units == range`, `admittedByAmplitudeCoupling` implies
`latentScale != notStated`. Two values follow from others and are read, not stored: the leaf-row fallback's reading
(below), and `workingWeightsVaryPerSweep` (`latent` is polyaGamma or gammaMixture).

The rows, each value checked against the site that reads it today:

| column | gaussian | studentT | probit | logistic | aft | ordinal | nbinom | multinomial |
|---|---|---|---|---|---|---|---|---|
| hasResidualScale | yes | yes | | | yes | | | |
| precisionChannelFree | yes | | | | yes | | | |
| carriesCensoring | | | | | yes | | | |
| takesTrials | | | | yes | | | | |
| carriesResidualDf | | yes | | | | | | |
| carriesShape | | | | | | | yes | |
| carriesOrdinalThresholds | | | | | | yes | | |
| admittedByAmplitudeCoupling | yes | | yes | yes | | | | |
| admitsSinglePrecision | yes | yes | | | | | | |
| rescalesLatents | | | yes | | | | | |
| scoresScaledFits | | | | yes | | | | |
| takesSharedLevelShift | yes | | yes | yes | | | | |
| units | range | range | none | none | range | none | countShift | none |
| latentScale | fromResponse | fromResponse | standardNormal | logisticDistribution | fromResponse | notStated | notStated | notStated |
| latent | none | gammaMixture | truncatedNormal | polyaGamma | truncatedNormal | truncatedNormal | polyaGamma | none |
| weights | precisionOrFrequency | precisionOrFrequency | membership | counts | none | membership | counts | counts |
| support | real | real | binary | binary | real | categoryIndex | count | categoryCounts |

Notes on the rows:

- Student-t follows every "gaussian" site today, so each column keeps what that site does for it now (it draws sigma,
  carries units, admits single precision, reads its weights as gaussian's, reads the response for its leaf rows),
  except where the code already treats it apart: the variance-forest refusal's finite-df term becomes
  `precisionChannelFree` false, the df block becomes `carriesResidualDf`, and amplitude admission becomes false. That
  last one is a new engine refusal (the amplitude factory refuses gaussian with a finite residual df, which the
  amplitude chain silently ignores today); the bridge refuses the combination first with "Student-t residuals", so no
  message moves (Calls made, 6).
- `latentScale` is read only by the calibration map, which only admitted kinds reach. Ordinal, nbinom and
  multinomial state none (`notStated`): today's ordinal arm is unreachable, and admitting any of the three later fails
  the build until its row states a scale (Calls made, 7).
- Multinomial's `weights` is counts: a multinomial sampler takes count weights
  ([`enforceMultinomialWeightPolicy`](../../src/R_interface_bartcore.cpp) at creation and in setWeights), and today it
  reports logistic, so `familyCarriesNoWeights` answers false for it in `bartcore_setWeights` before the
  counts-mutation branch. A row of none would refuse it there with aft's message. The implementer confirms the
  policy matches logistic's reading of counts, else gives multinomial a value of its own.
- The leaf-row fallback reads `units`: range reads the response less its offset, countShift the response, none
  nothing. All eight rows agree with today ([SC0 is on main](#sc0-is-on-main)).
- `takesSharedLevelShift` holds for the kinds [`sharedLevelShiftApplies`](../../src/bartcore/chain.hpp) names today. They
  are the kinds the amplitude coupling admits, for another reason, so the two stay two columns (Calls made, 17).
- `latent` is what `latents()` returns: multinomial's Polya-Gamma variates live in its coupling, so its row says none.
  `workingWeightsVaryPerSweep` holds in the three rows that override it today (logistic, Student-t, nbinom), and
  `SamplerShape::holdsPolyaGammaLatents`, new since November, is `latent == polyaGamma`; SC1 drops the field if its one
  reader can read the row.

### The kind and the request

`ResponseFamily` stays the factories' request type (six values; Student-t is gaussian with a finite residual df).
One exhaustive function, `responseKindFor(ResponseFamily, double residualDf)`, holds the rule "a finite residual df
selects Student-t", which today lives in the chain's construction switch and the factory's variance-forest refusal;
the multinomial factory names its kind directly. A finite df is ignored off gaussian, as the chain's construction switch
ignores it today, and the bridge's "resid.df requires gaussian" refusal runs before the function is reached. The 753
tests/cpp lines that build samplers by family keep working
(Calls made, 4). `Chain` drops its `family_` member and holds a pointer to its row, set once at construction;
`SamplerShape` gains `responseKind` and loses `family`, `carriesShape` and `carriesResidualDf`, which the row answers.
The C bridge maps the kind to `dbarts_family` in one exhaustive switch (Student-t to GAUSSIAN, as dec-B615 has it;
multinomial to MULTINOMIAL), replacing the counts-mutation fingerprint in `dbarts_sampler_family` (retired: [`dbarts_sampler_family`](../../src/C_interface.cpp)).

### Optional steps

The two moves some kinds have stay as they are, virtuals of `ResponseModel` that two classes override:
[`scaleLatents`](../../src/bartcore/model.hpp) (the probit rescaling step) and `logLikelihoodAtScaledFits` (the
collapsed scale move's evaluator). Whether a kind has one is the row's flag, not its name:
[`forestRescaleApplies`](../../src/bartcore/chain.hpp) reads `facts_->rescalesLatents` where it reads the probit name,
and `collapsedRescaleApplies` reads `facts_->scoresScaledFits` for logistic, each still conjoined with the scale-orbit
conditions, the toggle and the finite k-prior scale it has now. The base's defaults, unreachable once the flag is asked
first, stay as they are; test_response_facts.cpp checks each flag against the class: with the flag the move's function
answers, without it the base's default does (Calls made, 3).

### The core and the capability object

A function joins a facet when its whole refusal condition is a creation fact; the facet's presence is that fact.
A function whose answer off a shape is a true value (a count of 0, an empty tally, a null `latents()`) stays in the
core; so does a function a caller sweeping every sampler calls unconditionally, where it is a no-op off a shape. A
refusal narrower than its facet (an index naming no forest, a non-map forest, no test rows) stays a returned refusal
inside the facet. By that rule the partition, checked function by function by the critique, which the implementer
confirms against each function's documented refusal:

| facet | functions | present when |
|---|---|---|
| `ResidualScaleControl` | setSigma | row.hasResidualScale and no variance forest |
| `CensoringControl` | setSurvivalStatus | row.carriesCensoring |
| `ResidualDfControl` | setResidualDf | row.carriesResidualDf |
| `ShapeControl` | setNegativeBinomialShape, shapeParameter | row.carriesShape |
| `BinomialCountsControl` | setBinomialCounts | built with trials (row.takesTrials) |
| `VarianceForestSurface` | predictVariance, currentVarianceFits | a variance forest is built |
| `AmplitudeCoupling` | amplitudes, setForestBasis, setForestBasisRescaled, predictPerForest, setForestWeights, setForestMapSd, setForestCoefficientPrior | the amplitude coupling |
| `CountsCoupling` | setCounts, setCategoryOffset, setCategoryTestOffset | the counts (softmax) coupling |
| `AdditiveLocation` | fitsWithoutOffset | every coupling but the counts coupling |
| `LengthscaleControl` | setLeafLengthscales | a GP leaf |

Kept in the core by the rule: `setResidualPrior` (`$setModel` calls it on every sampler; a no-op off a residual
scale), `rederiveStandardization` (a constant leaf's empty answer is the true one, and `rederiveAfterInstall` and
`$setPredictor` call it whatever the leaf), `sampleVarianceForestFromPrior` (documented as a no-op on a homoscedastic
sampler, which R's prior-draw sweep calls unconditionally) and `numForestAmplitudes` (0 off the coupling, as
`SamplerShape::numAmplitudes` answers).

That moves 20 virtuals off the core; `totalAmplitudes` goes (it duplicates `SamplerShape::numAmplitudes`) and
`capabilities()` comes, so the core holds 74 (SC3 recounts). The eleven functions added since
November all stay: eight are asked of every sampler, and `setLatentMethod`, `setLatentTestSettings` and
`latentStepCounts` are a documented no-op or zero for a kind without Polya-Gamma draws. `SamplerShape` loses `hasVarianceForest`, `holdsTrials`,
`supportsForestWeights` and `forestReportingIsDefined` (both true exactly on the amplitude coupling, so its presence
answers them; either stays a value if the implementer finds a sampler where it is narrower), and
`supportsCountsMutation`. (`supportsActiveRows`, true for every class, goes in SC1 with its virtual and the bridge's
unreachable refusal, Calls made, 5.)

The capability object, `SamplerCapabilities`, is a trivially destructible struct of facet pointers, computed at each call
of the virtual `capabilities()` from the row, the coupling, the leaf type and the variance forest (Calls made, 13).
Nothing is stored, so no pointer to the sampler itself can dangle and no second copy of a creation fact can disagree with
the first; the cost is one virtual call and ten tests at an entry of the bridge, never in a sweep. The facets are
interfaces with protected non-virtual destructors that `Sampler<L, ResidT>` implements; a const sampler's query hands
facets whose mutators it cannot call (two structs, or one templated on constness: the implementer's choice, the reviewer
checks there is no const hole). The bridge asks:

```cpp
if (auto* control = sampler.capabilities().residualScale)
  control->setSigma(value);
else
  refusePinnedSigmaChange(sampler, "$setSigma");
```

How each question is asked afterward: a count, a value or a setting that a setter moves comes from `shape()`, fetched
once per entry; a fixed fact of the kind from `responseFacts(shape.responseKind)`; a function set from
`capabilities()`. The C header's capability statuses (dbarts_sampler_setSigma's UNSUPPORTED, getLatents' 0) read the
facet and the row; dbarts.h's "test it once at setup" holds by construction, since presence never changes.

The engine's own refusals stay. `Sampler<L, ResidT>` implements every facet in every instantiation, so presence is a
run-time fact, and code holding `Sampler` directly (tests/cpp, internal callers) can still call an absent facet's
function. Each returned refusal or guard that exists today stays and is pinned in tests/cpp through `Sampler`: among
them [`fitsWithoutOffset`](../../src/bartcore/chain.hpp)'s refusal off one location, `currentVarianceFits`' false
with no variance forest, and [`Chain::setSigma`](../../src/bartcore/chain.hpp)'s return under a variance forest
(Calls made, 15). `Chain::setSigma` writes sigma today on a kind with no residual scale (probit), which no bridge path
reaches; it gains the same guard read from the row, unless a tests/cpp caller relies on the write, which the
implementer then reports. Its engine callers were read: `Sampler::setSigma` (the bridge and C entries, which the facet
now gates); `Chain::setResidualPrior` (already only on a kind with a residual scale and no variance forest); and
`Chain::moveScale`, which writes back `sigma()`, that is 1 times a unit scale of 1 on a unit-scale kind, so the
guard skips a write of 1 and is neutral. The state install and the constructors write `sigma_` directly (the install
under `drawsSigma()`), not through `setSigma`, so the guard does not reach them; any other effect would show in the
trio. The claim that the bridge's
check and the engine's answer agree is a claim about calls through the capability object.

### The fold

`Sampler<L, ResidT>` derives `final` from `SamplerBase`, each method that implements the interface marked
`override`; the shape fill moves from the forwarder into `Sampler::shape()`; `Sampler::shape(chainNum)`, which
collides with it, becomes `shapeParameter`, the interface's name; the factories return `std::make_unique<Sampler<L,
ResidT>>` (the ingestion check kept, `makeIngestingFacade` renamed). Virtuals take no default arguments; the short
spellings callers use become non-virtual overloads on the base, re-exposed in `Sampler` by using-declarations as the
dense convenience spellings already are (Calls made, 9). Calls inside `Sampler` devirtualize; every bridge call is
still one virtual hop, as today.

### Relation to chain-split (dec-B764)

Neither plan blocks the other; both cite by symbol, and whichever lands second rebases.

- SC1 touches `Chain` at its constructors, the 36 fact sites and the `family_` member; chain-split's per-concern
  headers move those definitions. The conflict surface is the three constructors, `setResidualPrior`,
  `carriesUnits`, the two rescale predicates, `buildVarianceForest`'s gate and the anchor trio
  ([`latentScaleAnchor`](../../src/bartcore/chain.hpp), [`derivedForestSdUnit`](../../src/bartcore/chain.hpp),
  [`rowsForBasisScale`](../../src/bartcore/chain.hpp)).
- The record serves chain-split's acceptance bar: the calibration-map class can take the row's `latentScale` and the
  response's scale accessors as inputs, instead of reading `Chain`'s family, so it reaches nothing back in `Chain`.
- The forest-structure base is untouched here. `VarianceForestSurface` is implemented by `Sampler` over the chain's
  variance-forest functions; if chain-split renames them, the facet's implementation follows.
- The couplings' base class keeps its capability virtuals here. SC3 reads them in one place, `capabilities()`,
  so a later change of that class (a coupling kind in place of its booleans) touches one reader.
- Order: SC1 to SC3 are before 1.0-0 (dec-B1006), chain-split after it (dec-B764, dec-B987).

### Relation to the host-neutral engine

- Its S2a and S2b are built, so SC1's bridge half converts the name tests where they leave them: validators in
  src/bridge_core.cpp, `refusedAmplitudeFamilyReason`, `defaultLeafScale` and the build stage's own tests in
  src/sampler_build.cpp. On main as it stands SC1 would convert 13 functions those slices move or replace, and then
  about 9 more in their rebase (Calls made, 18).
- The build stage calls the factories, whose signatures SC1 to SC3 keep (`ResponseFamily` in, `SamplerBase` out).
- S3 comes after SC3 (dec-B1006) and reads the new shape: `usesVarianceForest` from `capabilities().varianceForest`,
  `usesStudentResidual` from the row's `carriesResidualDf`, `family` from the kind map. S3 removes
  `dbarts_sampler_family` (retired: [`dbarts_sampler_family`](../../src/C_interface.cpp)), which SC1 converts: one function written twice. The header
  sentence on family growth (capi-sampler-info) is S3's.

### What the engine rework changes here

Read slice by slice against engine-abstractions.md: neither ruling loses a part or changes shape.

- S6 folds the factories' refusal lists into one function and the store builds into one, so it rewrites about nine small
  sites SC1 and SC2 convert (retired: [`varianceForestIsRefused`](../../src/bartcore/factory.hpp),
  retired: [`trialsAreRefused`](../../src/bartcore/factory.hpp), the factories' returns). S6 first would save an hour or two and
  hold the header until S6 is in.
- S4 merges the predict entries, so it rewrites `predictVariance` and `predictPerForest`, which SC3 puts on facets, and
  [`predict`](../../src/bartcore/facade.hpp), with the bridge's two callers: five functions, about an hour, for whichever
  of the two merges second. S4 waits for S2 alone, so SC3 is likely the first.
- S5 removes `SamplerShape::testFitsAreDefined`, a field SC2 moves with the shape fill. S7's third weight sum asks
  whether the weights change every sweep, which it then reads from the row.
- S2, S3, S8, S9, S12 and the latent-draw slices share no function with SC1 to SC3 (the latent slices rewrite the
  response classes' draws; SC1 adds rows beside them), so they are built at the same time.
- The Sampler constructors installing the creation mask themselves (board item sampler-core-and-capabilities) goes to
  S6, which writes the constructors' shared part once.

## Slices

Two features, one after the other. SC1 is its own (dec-B767). SC2 and SC3 are one (dec-B763): one branch, each slice
reviewed and gated on it, merged to main once, so main never holds `Sampler` final over the full 94-function interface,
the shape the ruling revised away from. Tier: changes draws if wrong, so the engine tier of
[Process by risk](README.md#process-by-risk) in each, an opus review that runs the mutants.

### SC1: the records (engine, factories, bridge)

One branch, two halves, one review. The engine half (steps 2, 3 and 7) changes only src/bartcore and tests/cpp, which
the header branch's bridge half does not touch in src/bartcore, so it starts now, on main. The bridge half (steps 4 to 6)
starts once G1 is on main or on G1's branch as reviewed. Until it is done `SamplerShape::family` and the fields step 4
removes stay, filled from the row.

Steps:

1. Recount the name tests on the slice's base by the rule in scratch/plan-core/name-tests.md; a test a landing added
   since joins the slice. The recount also names the tests that stand for a kind without its name: the counts-mutation
   fingerprint for multinomial (`supportsCountsMutation`, 14 bridge reads, which SC3 moves), the build stage's
   `isMultinomial` and `model.responseIsBinary`.
2. model.hpp: `ResponseKind`, the column enumerations, `ResponseFacts`, a row in each of the eight classes, the
   table and its static checks, `responseFacts`, `responseKindFor`.
   The fact virtuals go (`supportsActiveRows`, `workingWeightsVaryPerSweep`, the three `carries*` queries become
   reads of the row at their callers), and the four unit-scale classes drop their four scale overrides for base
   defaults of 1, 1, 0, 1 (Calls made, 8). Remove the stale comment "only the binary families fix it".
3. chain.hpp, facade.hpp, sampler.hpp: the 47 F sites read the row, `withResponseFallback` reading `units`; the two
   construction switches key on the kind (Student-t its own arm in the single-forest one); `family_` goes from `Chain`;
   the multinomial chain and sampler carry kind multinomial.
4. The bridge, its R half, src/bridge_core.cpp and src/sampler_build.cpp: the 52 F sites read `responseFacts(kind)`;
   `refusedAmplitudeFamilyReason`, `enforceBinaryWeightPolicy`, `dropsUnitWeights`, `defaultLeafScale` and
   `supportFamily` key on the kind with their wording or constant kept at the reader (`defaultLeafScale` mirrors R's
   default, a model setting the record does not hold), and `supportFamily` maps Student-t to its own kind (its
   "documentary" gaussian arm goes); `SamplerBuild::refuseForestComposition` (on main
   `refuseUnsupportedAmplitudeComposition`) keeps its cascade order, the family reason read from the request's base kind
   so "Student-t residuals" still fires where it does; `dbarts_sampler_family` maps the kind. `SamplerShape` gains `responseKind`, loses `family`,
   `carriesShape`, `carriesResidualDf` and `supportsActiveRows` (with the bridge's unreachable refusal). Wherever a
   switch gains a Student-t arm, that arm does what the gaussian arm does today.
5. Before each bridge site is converted, its implementer names the tinytest pin that would fail if the site read
   the wrong column, in a table in the landing note; where none exists (the unresolved-sigma refusal of a flat
   creation and the single-precision refusal looked thin), a pin joins the slice. Every site a multinomial sampler
   reaches today reading `logistic` gets the same answer from the multinomial row, or is shown unreachable; the
   landing note lists each, `bartcore_setWeights`' `familyCarriesNoWeights` among them, and a bridge-level or
   tests/cpp pin holds multinomial's count weights accepted there.
6. The build stage keeps `ResponseFamily` for what the caller asked for (`SamplerBuild::readFamily`); its other tests
   read the row of the kind it resolves.
7. tests/cpp, a new suite `test_response_facts.cpp` (added to the Makefile's sources, main.cpp and the suite list of cpp-tests.yaml's
   leak job, which fails on a suite it does not name): for each of the
   eight classes, built on a small fixture, its virtual answers match its row: `initialSigma`, `fitScale`, `fitShift`,
   `sigmaScale` and `getScale` against `units` and `hasResidualScale`; `latents()` non-null exactly where `latent` is
   not none, after a refresh; the two flagged moves' functions answering exactly where their flag is set; working
   weights changing across `refreshLatents` exactly where `latent` is polyaGamma or gammaMixture; the global blocks
   present exactly where their column says; `setBinomialCounts` accepted exactly on a trials-built logistic;
   `setSurvivalStatus` reaching the class exactly on aft. Plus a bitwise pin of the logistic anchor at
   `std::numbers::pi / std::sqrt(3.0)` through the test peer.

Size: ~310 engine lines written and ~120 removed, ~220 bridge lines touched, ~270 tests/cpp. Cost: agent ~9, review
~4, gates ~1.5.

### SC2: the fold

Steps: `Sampler` final over `SamplerBase` as in [The fold](#the-fold); `SamplerFacade` deleted; the factories build
`Sampler` directly; tests/cpp/engine.cpp instantiates `Sampler` where it names `SamplerFacade`;
default arguments off every virtual, the short forms as non-virtual base overloads;
test_facade.cpp's forwarding rows go (each compared a call through the base with the same call on `Sampler`, which
`override` now makes one function); the rows that check engine behavior no other suite checks (the partly filled
and wrapped saved-tree store, the two-chain and two-forest confusables) move to test_sampler.cpp, listed in the
landing note; test_shape.cpp reads `Sampler::shape()`. A clang-tidy run with `google-default-arguments` over
facade.hpp and sampler.hpp, clean: clang-tidy is not on PATH here but at /opt/homebrew/opt/llvm/bin/clang-tidy, run
with tests/cpp's include flags after `--` (or a compile database). It does not see a wrong default in a non-virtual
overload, which mutant 13 covers. Reviewed and gated on the SC2-SC3 branch; not merged alone.

Size: ~250 lines written; ~420 engine and ~1,250 tests/cpp removed. Cost: agent ~5.5, review ~2.5, gates ~1.

### SC3: the core and the capability object

Steps: the facet interfaces and `SamplerCapabilities` as in [The core and the capability
object](#the-core-and-the-capability-object); `Sampler` implements the facets and computes the object at each call from
the row, the coupling's existing predicates, the leaf type and the variance forest; the 20 functions leave
`SamplerBase`; `totalAmplitudes` and the presence fields go; the bridge's 31 presence reads and 26 facet calls ask
`capabilities()`, the C entries' capability statuses among them; tests/cpp `test_capabilities.cpp`, added in the same three places and built on
test_facade.cpp's fixtures (gaussian, probit, logistic, binomial, Student-t, aft, ordinal, nbinom, BCF, multinomial,
variance forest, linear, GP, monotone): each fixture's object has exactly the facets its record and shape imply; for
every fixture and every facet, the facet is present exactly where the engine's own function, called through `Sampler`,
does not refuse (a void setter: changes a value), so each returned refusal or guard an absent facet also covers is
compared and not only pinned; and each facet's functions answer through the facet as through `Sampler` ([The core and
the capability object](#the-core-and-the-capability-object)). The SC2-SC3 branch merges once, after SC3's review and the
branch's full gates.

Size: ~600 lines touched (facade.hpp ~150, sampler.hpp ~120, bridge ~180, tests/cpp ~250, net ~100 removed).
Cost: agent ~7.5, review ~3, gates ~1.

## Verification

Per slice, in its own worktree and libraries, every install `--preclean` (vtables and class layouts change):

    tools/local-checks.sh <absolute library>                  # once, on the reported commit: suite and tests/cpp

GitHub runs the rest and nobody repeats it (dec-B1017; [CI](README.md#ci) describes what is built today): before the
merge the package check on Linux and Windows, lint, the check that draws have not moved, the exact gates, the C++ tests
and one memory check; nightly valgrind, the other memory check, the Mac and the statistical comparison. The builder runs
the compares below while working where they help, and the reviewer for mutants 2 to 4. A mutant runs first against the
one suite (`./test_bartcore <suite>`) or R test file that should catch it:

    R CMD INSTALL --preclean --configure-args=--enable-reference-build -l <reflib> .
    export R_LIBS=<reflib>                                    # dbarts:::buildInfo()$mode is "reference"
    Rscript benchmarks/R/equivalence.R compare benchmarks/baselines/equivalence-41890bd7.rds --bitwise --strict-coverage
    Rscript benchmarks/R/bcf-equivalence.R compare benchmarks/baselines/bcf-equivalence-41890bd7.rds --bitwise
    Rscript benchmarks/R/multinomial-equivalence.R compare benchmarks/baselines/multinomial-equivalence-41890bd7.rds --bitwise

The three baselines are MANIFEST's current rows on 2026-12-25 (61, 19 and 12 scenarios); a slice reads MANIFEST again at
its start, since S7 re-records them.

Expected: `local-checks PASS`, every message pin unchanged; each compare prints its full count of "identical draws (same
RNG stream)" lines and no "max |z|" line (Gate hygiene). SC1 and SC3 add a test file to `.github/valgrind-targeted.txt`
where they reach a new error path of the bridge. The SC2-SC3 branch runs `tools/local-checks.sh` once more at its tip.
The orchestrator's own check, each landing: `bench-cells.R` on `numeric`, `logistic` and `variance` at 200 and 5,000
rows, main against the branch; expected level (the record is read a handful of times per sweep per chain, never per
row).

## Mutants

The reviewer runs each on the slice's tree, rebuilds `--preclean`, and records which gate failed; a mutant no gate
catches is a finding, answered with a pin. `touch` each reverted file.

SC1:
1. Student-t's `precisionChannelFree` true: test_response_facts fails, and a variance forest with a Student-t
   residual is no longer refused (test-heteroscedastic.R's "variance forest does not support" pin).
2. Student-t's `hasResidualScale` false: sigma pinned on a Student-t fit; equivalence.R's Student-t scenario
   fails bitwise (no arm64 snapshot holds a Student-t fit).
3. `responseKindFor` ignores the residual df: every Student-t fit becomes gaussian; equivalence.R's Student-t
   scenario and the tinytest files that read a df channel fail.
4. The logistic anchor written as `std::numbers::pi * (1.0 / std::sqrt(3.0))`: the bitwise anchor pin fails; record
   whether bcf-equivalence's logistic scenario also catches it.
5. nbinom's `units` range: a constant count response's transform is accepted where it is refused; the state and
   anchor tests fail.
6. Two rows swapped in the table: the build fails on the index check.
7. `scoresScaledFits` true on probit: the build fails on the static check. True on nbinom, which the static check
   allows: test_response_facts fails, the class having no evaluator.
8. The bridge's `refusedAmplitudeFamilyReason` read from the Student-t row: test-bcf-creation.R's
   "Student-t residuals" pin fails on message order.
9. `requireResolvedSigmaEstimate` read for aft as having no residual scale: an aft flat creation with an NA sigma
   is accepted; the pin step 5 names or adds fails.
10. Student-t's `admitsSinglePrecision` false: a single-precision Student-t creation is refused. The row check does
    not see it (the mutant edits the row itself); the pin step 5 names or adds, a single-precision Student-t
    creation, fails.
11. Multinomial's `weights` none: `bartcore_setWeights` refuses a multinomial sampler's count weights with aft's
    message; the bridge-level or tests/cpp pin step 5 adds fails (R's `$setWeights` refuses multinomial first, so no
    existing tinytest sees it).

12. `takesSharedLevelShift` true on Student-t: test_response_facts does not see it (the mutant edits the row); the pin
    that a Student-t sampler refuses the shared level move fails (the reviewer confirms one exists, else adds it).

SC2:
13. A default argument re-added to a virtual with a value different from the base overload's: clang-tidy flags it.
14. A non-virtual short form passing `SplitPlacement::byValue` where the default is `byPosition`: clang-tidy does not
    see it; the tests/cpp row that calls the short form and compares with the long form's `byPosition` fails (the
    reviewer confirms one exists, else adds it).
15. `Sampler::shape()` fills `numSavedDraws` from the store's capacity: test_shape fails.
16. `createSampler` builds the GP instantiation for a linear designation: the leaf tests fail.

SC3:
17. `varianceForest` present on a homoscedastic gaussian: test_capabilities fails; predictVariance reaches a sampler
    with no variance forest.
18. `residualScale` present under a variance forest: the setSigma capability arms of test-capi.R and the tinytest
    pinned-sigma refusal on a heteroscedastic sampler fail (the reviewer confirms both arms exist, else adds them).
19. `countsCoupling` absent on multinomial: `dbarts_sampler_family` and the R count setters' pins fail.
20. `binomialCounts` keyed on the row alone (present on a binary logistic): test-count-response-doors.R's refusal
    fails.
21. `fitsWithoutOffset`'s refusal off one location removed, now that the facet is absent there: the tests/cpp pin
    through `Sampler` fails.

## Open calls

None: nothing here changes what a user sees. That the bridge half it builds on merges ahead of the header stage is an
agent's call, in engine-abstractions.md: [The bridge half merges
first](engine-abstractions.md#the-bridge-half-merges-first).

## Calls made

1. The records first (engine and bridge together, one slice), as the expert synthesis advised ("Q3 first, so the
   capability object is filled from the record"). Alternative: the bridge's half its own slice (one more gate battery
   and review, about 4 hours).
2. Every family name test classified F, S, P or K, and only F replaced; exhaustive switches whose arms build objects
   or carry R's wording stay, keyed by the kind. Alternative: a name column in the record and the wording composed
   from it, which puts text in the engine's record.
3. The two optional moves read the row's flag and keep their virtuals, checked in tests/cpp. Alternatives: an interface a
   move, tied to its flag by `std::is_base_of_v` (the MCMC review's sketch), two classes and a pointer more for two
   moves one class each has; a required evaluator on every class (writes evaluators no move calls).
4. `ResponseFamily` stays the factories' request type, the kind derived by one function. Alternative: the factories
   take `ResponseKind`, which touches 753 tests/cpp lines and the build stage.
5. `supportsActiveRows` deleted, every class answering true. Alternative: a record column that is true in every row.
6. Student-t not admitted by the amplitude coupling, the engine refusing what it now ignores. Alternative: admit it
   and keep building a gaussian response, dropping the residual df in silence.
7. `latentScale` is `notStated` for ordinal, nbinom and multinomial, all unreachable, so admitting any of them forces
   the question (the critique's advice; the first draft gave ordinal `standardNormal`). Alternatives: ordinal's
   model value, which changes an unreachable arm away from verbatim; today's empirical arm for every non-binary row.
8. The four scale accessors default to the unit scale in the base, the tests/cpp row check catching a class that
   should override. Alternative: keep them pure, the four unit-scale classes repeating them.
9. No default arguments on virtuals; short forms as non-virtual base overloads. Alternative: the non-virtual
   interface idiom, a public non-virtual function over a private virtual for every entry.
10. The bridge's "logistic restates its weights after setData" stays a kind test: it is family behavior, and the
    nearest fact (counts and precision latents) also covers nbinom, whose setData does not need it.
11. The forwarding test's rows deleted, not kept as smoke tests, the behavior rows moved.
12. The couplings' base class and its capability virtuals left to chain-split.
13. The capability object is one struct of typed facet pointers, null where absent, read by one query (option (a)),
    because it is the memo's "queried capability object" with the fewest virtuals, the answer and the refusal are one
    fact, and dbarts.h's "test once" holds by construction. It is computed at each call. Alternatives: the struct stored
    at construction, a second statement of facts the sampler holds and pointers to itself; (b) a query virtual per
    facet,
    the same
    design with about 20 virtuals in place of one; (c) a second all-in interface, each function still refusing,
    which does not meet the ruling.
14. SC2 (the fold) before SC3 (the shrink) on the one branch, because the end state is the same and the forwarding
    class and its test table are not rewritten into facets only to be deleted (about 2 agent-hours). With one merge
    main never sees the order. Alternative: SC3 first, the facets implemented by `SamplerFacade`.
15. Each returned refusal or guard an absent facet also covers stays in `Sampler` and is pinned in tests/cpp through
    it. Alternative: the facet overrides private in `Sampler`, reachable only through the facet pointer, and the
    whole-facet refusals turned into asserts, which churns test_sampler.cpp's direct calls.
16. The default node scale stays in the bridge, a switch over the kind with its constants at the reader: it is R's
    default, a model setting, not a fact of the kind. Alternative: a record column, which puts a front end's default
    in the engine and has no C++ reader for multinomial's value.
17. No record column for the leaf-row fallback, which derives from `units`; a column of its own for the shared level
    move, whose three kinds the amplitude coupling also admits, but for its own reason. Alternative: read one from the
    other, and a kind admitted to the coupling later would take the level move unasked.
18. SC1's bridge half starts from the header branch's bridge half, not from main as it stands. Alternative: main now,
    which converts 22 bridge functions twice; 9 of the 13 on main are moves, so 2 to 4 agent-hours.
19. SC1's engine half starts now, beside that rebase, on the branch the bridge half continues, with one review of both.
    Alternative: SC1 after the rebase, 3 to 4 hours later; or two slices, for a second review.
20. `latent` names the augmentation, now that `holdsPolyaGammaLatents` and the latent-draw slices ask which one it is.
    Alternative: none, location or precision, with the Polya-Gamma question kept a virtual.

Implementation choices the critique leaves to the implementer, each reported in the landing note: the capability
object's const view (two structs or one templated on constness, the reviewer checking for a const hole); record names;
`admittedByAmplitudeCoupling` as a column or as the coupling's predicate
over the row (the factory's stated reasons are `notStated`, censoring and a global block); the scale-accessor defaults
(call 8).

## Not verified

- The facet partition was checked by reading (the critique traced each presence against its function's refusal),
  not by a build; the implementer confirms it.
- Whether multinomial's count-weight policy matches logistic's reading exactly (A1): if not, multinomial's
  `weights` gets a value of its own.
- The eleven functions added since November stay in the core by the rule above, read from their comments
  (`setLatentMethod` and `latentStepCounts` answer truly for a kind without Polya-Gamma draws), not by a build.
- The counts of the bridge half are from the header branch as it stands, not from its rebase onto main.
- Settled since the first draft: bcf-equivalence reaches the logistic anchor (its logistic scenarios build from a fresh
  data object, so `latentScaleAnchor` sets every forest's node scale; the critique's reading).

## Cost

| slice | lines | planned hours | expected |
|---|---|---|---|
| SC1 records | ~800 written, ~120 removed | ~14.5 | 5-7 |
| SC2 fold | ~250 written, ~1,670 removed | ~9 | 3-5 |
| SC3 core and capabilities | ~600 touched, ~100 net removed | ~11.5 | 4-6 |
| total | ~1,650 written, ~1,900 removed | ~35 | 12-18 |

November's total was ~42.5: SC0 (6.5) is gone; the counts grew on main (name tests 129 to 137, functions 83 to 94) and
by 30 tests in the bridge half, about 2 hours; the gates GitHub now runs take off about 3. The expected hours are 0.3 to
0.5 times the planned ones: rewrites that move no draw and need no timing took a quarter to a half of plan, reviews in
([Totals](engine-abstractions.md#totals)).

## Landing note: SC1

Built 2026-12-22 in four commits on the bridge half of host-neutral-engine: the record and its table; the chain, the
sampler and the factories reading it; the bridge reading it; the removals. The calls made are dec-A654. No draw,
message or default moves and dbarts.h is untouched. The counts on that base were the appendix's: R_interface_bartcore.cpp
35, bridge_core.cpp 25, sampler_build.cpp 39 and its header 1. What still names a family is the parse of a request and
the map from it to a kind; what still names a kind is a switch that lists all eight.

- `Sampler` and `SamplerShape` answer `responseKind()` and [`facts()`](../../src/bartcore/facade.hpp).
- `holdsPolyaGammaLatents` left the shape too, its one reader asking the row's `latent`.
- [`setActiveRows`](../../src/bartcore/model.hpp) of a response is pure and returns nothing: every response takes a mask,
  so the answer that a family has none went with the flag.
- A creation weight read as a precision asks `hasResidualScale`, not the weights column: aft's column says none, and
  its weights have a message of their own.
- An aft request with a residual df and a variance forest is still refused by the factory, by a test beside the row.

Each bridge site, the fact it reads and the test that fails on the wrong one. "C++" is the suite bridge_core of
tests/cpp; "R first" marks a rule R refuses ahead of the C++, where that suite is the only pin; "new" marks a pin added
before the conversion.

| site | reads | pin |
|---|---|---|
| parseSamplerSpecification, unit weights | the kind (dropsUnitWeights) | C++ (new): such weights draw as none would, so no R test can tell |
| fillSpecification, precisions | hasResidualScale | none can: aft's weights are refused, every other row agrees |
| fillSpecification, residual df | carriesResidualDf | test-convergence-diagnostics.R, test-setmodel-parameters.R, test-pointwise-loglik.R |
| applySurvivalStatus | carriesCensoring | test-sampler-bridge-errors.R (new) |
| bartcore_createFromHandle, a fold's whole data | the kind | test-large-counts.R, test-data-handle.R |
| requireResolvedSigmaEstimate | hasResidualScale | test-sampler-bridge-errors.R (new for aft and probit) |
| SamplerBuild::readWeights, precision | hasResidualScale | C++ (R first) |
| readWeights, trials | takesTrials | C++ (new for nbinom; R first) |
| readResponse, category count | support | C++ (R first) |
| validateResponseAndShape, shape | carriesShape | C++ (new); test-frequency-counts-bridge.R, test-large-counts.R |
| readResponse, status | carriesCensoring | C++ |
| refuseBadPriors, sigma | hasResidualScale | C++ (new) |
| refuseBadPriors, df | carriesResidualDf | C++ (new) |
| fillOptions, fixed sigma | hasResidualScale | C++ (new) |
| fillOptions, df, categories, shape, status | the global blocks, carriesCensoring | C++ |
| fillOptions, counts | weights, hasResidualScale | C++ (new for Student-t, nbinom, probit) |
| refuseSinglePrecision | admitsSinglePrecision | C++ (new for aft); test-sampler-bridge-errors.R (new) |
| refuseForestComposition, reason | admittedByAmplitudeCoupling, wording by kind | C++ (new; R first) |
| refuseForestComposition, leaf scale | the kind (defaultLeafScale) | C++ (new); test-bcf-family.R, test-bcf-creation.R |
| readFamily | the kind | C++ |
| refuseSavedGPDrawReanchor, refuseChainOffsetRederivation | units | test-gp-updatescale-families.R, test-capi.R |
| enforceBinaryWeightPolicy | the kind | C++ (new for Student-t); test-binary-weight-mask.R, test-binomial-bridge.R, test-sampler-errors.R |
| refuseBinaryWeightChange | weights | C++ (new); test-logistic-weight-swap.R, test-multinomial-setdata.R |
| validateResponseSupport | support, takesTrials | C++ (new for trials); test-ordinal.R, test-augmentation.R, test-binomial.R |
| refuseSwappedResponse, count cap | carriesShape | test-frequency-counts-bridge.R |
| sigmaIsPinned | hasResidualScale | test-sampler-errors.R, test-aft-heteroscedastic.R; C++ |
| familyCodeOf | the kind | test-capi.R (new for logistic, aft, ordinal, multinomial) |
| recorded shape and df channels | carriesShape, carriesResidualDf | test-nbinom.R, test-convergence-diagnostics.R, test-fit-descriptors.R |
| setResponse, status | carriesCensoring | test-sampler-bridge-errors.R (new) |
| setData, aft refused | carriesCensoring | test-logistic-weight-swap.R |
| setData, counts on a binary logistic | takesTrials | test-count-response-doors.R, test-binomial.R |
| setData, setWeights, count cap | carriesShape | test-frequency-counts-bridge.R |
| setData, supplied range | units | test-sampler-bridge-errors.R (new) |
| fillResidualParameters | hasResidualScale | test-setmodel-parameters.R (new for aft, Student-t) |
| installs of a df, of a shape | carriesResidualDf, carriesShape | test-setmodel-parameters.R |
| latent step counts | latent | test-fractional-weights-embedding.R, test-latent-draws.R |
| the shape in force | carriesShape | test-nbinom.R, test-setmodel-parameters.R |
| bartcore_anchor | units | test-sampler-bridge-errors.R (new) |
| dbarts_sampler_setResponse, ordinal | support | test-capi.R |
| dbarts_sampler_family, Student-t | the kind | test-capi.R |
| responseKindOf (augmentation helpers) | the kind | test-augmentation.R |

What a multinomial sampler reaches, where each site read "logistic" before:

| site | before | now |
|---|---|---|
| creation: readWeights' precision and trials | refused in the multinomial branch, ahead | the same; its row holds the multinomial row |
| creation, setData, setWeights: unit weights | dropped by a test of its own | dropped by its kind |
| creation: refuseBadPriors, fillOptions | logistic: no sigma, no df, no shape; counts read ahead | the row says the same |
| creation: single precision | refused by a test of its own | its row does not admit it |
| setWeights: refuseBinaryWeightChange | passes, as logistic's | passes, its weights being counts |
| setData: weights restated | the test excluded it by name | gone: the swap installs the weights itself |
| setSigma: sigmaIsPinned | pinned, as logistic's | no residual scale, pinned |
| updateScale's two guards, setData's supplied range, bartcore_anchor | no units | units none |
| setModel: fillResidualParameters | several forests refused ahead | no residual scale |
| latent step counts | not a Polya-Gamma response | latent none |
| dbarts_sampler_family | by the count matrix | by its kind |

It does not reach `enforceBinaryWeightPolicy` (its own rule reads its trials too), `validateResponseSupport` and
`refuseSwappedResponse` (every way in for one response vector refuses it) or `refuseForestComposition`.

## Landing note: SC2

Built 2026-12-23 on SC1's branch; the calls made are dec-A659. No draw, message or default moves and dbarts.h is
untouched. [`Sampler`](../../src/bartcore/sampler.hpp) is the one implementation of
[`SamplerBase`](../../src/bartcore/facade.hpp).

- The interface stays in facade.hpp, which sampler.hpp now includes, and the factories moved to a header of their own,
  [`createSampler`](../../src/bartcore/factory.hpp), since they build what sampler.hpp defines.
- `Sampler`'s reader of the shape r is `shapeParameter`, `shape` being the counts and capabilities.
- The dense spelling of `predictVariance` and the short ones of `savedTreeSlopes` and `savedTreeMasks` had no caller
  outside tests/cpp and are gone.

test_facade.cpp held 94 rows, one a virtual, and is deleted. Each row's comparison of a call through the base with the
same call on the sampler is what `override` now states. What the rows checked of the engine, and where it is checked
now ("moved" marks a test written into test_sampler.cpp from the row):

| engine behavior | rows | checked now |
|---|---|---|
| a read answers for the chain named: sigma, squared residuals, latents, latent counts, forest fits, split counts, trees | sigma, sumOfSquaredResiduals, latents, latentStepCounts, forestTotalFits, forestVariableCounts, flattenTree, savedTree | [`testReadsAnswerForTheNamed`](../../tests/cpp/test_sampler.cpp) (moved) |
| a read answers for the forest, slot and tree named | savedTree, savedTreeSlopes, savedTreeMasks, forestCalibration, numTreesInForest, numForestAmplitudes | the same (moved; the slopes and masks were compared by address, now by value) |
| the partly filled, then wrapped, saved-tree store | shape, run, currentSampleNum, savedSlotForDraw | [`testSavedDrawOrder`](../../tests/cpp/test_state.cpp), [`testStoppedRunKeepsEarlierDraws`](../../tests/cpp/test_sampler.cpp), test_shape.cpp's `numSavedDraws` |
| the case weights and the offset read back as installed, null once cleared | weights, offset, setWeights, setOffset | [`testInstallsReachBothChains`](../../tests/cpp/test_sampler.cpp) (moved) |
| sigma and the residual prior reach both chains, and the prior no tree prior | setSigma, setResidualPrior | the same (moved) |
| the rescaling step off and on; progress printed exactly while verbose | setRescaleTrees, setVerbose | the same (moved) |
| latent decisions widened in both chains, or none made under the split | setLatentTestSettings, setLatentMethod | the same (moved) |
| both chains step again after a change once fresh draws are off | setFreshLatentsAfterChange | the same (moved) |
| constant leaves have no standardization to derive again | rederiveStandardization | the same (moved); a linear leaf's in test_state.cpp |
| the grid, transform and map a sampler reports, by coupling | derivedRecords | [`testDerivedRecordsByCoupling`](../../tests/cpp/test_sampler.cpp) (moved) |
| a leaf covariate's new values refused under the scale left in force, nothing moved | refuseLeafCovariateColumn, setPredictor | [`testLeafCovariateRefusal`](../../tests/cpp/test_sampler.cpp) (moved) |
| the short spellings place splits by position | setPredictor, updatePredictor, setCutPoints | [`testShortSpellingsPlaceByPosition`](../../tests/cpp/test_sampler.cpp) (new; mutant 14) |
| the counts a sampler reports | shape, setTreeStorage, setNumThreads, setTestData | [`checkShapeMatchesAccessors`](../../tests/cpp/test_shape.cpp), with a negative binomial and a monotone sampler added |
| the predict thread count | predict, predictPerForest, predictVariance | [`testPredictThreadPartition`](../../tests/cpp/test_sampler.cpp) for predict; test-generics-multithreaded.R for the other two |
| chains on offsets of their own | chainsHoldOwnOffsets, restoreSharedOffset, isRunning | [`testSweepHookChainIsolation`](../../tests/cpp/test_sampler.cpp) |
| the transform kept or derived again | setOffset, setResponse, rederiveScale, setAnchor, getAnchor, fitScale | [`testRederiveScale`](../../tests/cpp/test_sampler.cpp), [`testScaleKeptStatus`](../../tests/cpp/test_sampler.cpp), test_state.cpp |
| data, predictors, test rows, grids | setData, setPredictor, updatePredictor, updatePredictorPerObservation, beginPredictorUpdate, setCutPoints, setTestData, setTestOffset | test_moves.cpp, test_model.cpp, test_monotone.cpp, test_state.cpp |
| state, donor forests, prior draws | getState, setState, installForests, sample...FromPrior, growFromRoot, liveSplitOnZeroProbability | test_state.cpp, test_moves.cpp, test_grow.cpp |
| forest settings | setModel, setMoveSettings, setForestTreePrior, setFittingLeafPrior, setForestNamedSd, setForestFixedK, setForestMapSd, setForestCoefficientPrior, setDart | test_sampler.cpp's test of each, test_state.cpp (DART) |
| amplitudes and bases | amplitudes, setForestBasis, setForestBasisRescaled, setForestWeights, predictPerForest, fitsWithoutOffset | test_sampler.cpp, test_state.cpp |
| counts and their offsets | setCounts, setCategoryOffset, setCategoryTestOffset, setBinomialCounts | test_sampler.cpp, test_frequency.cpp |
| a response's global blocks, censoring, the mask | setResidualDf, setNegativeBinomialShape, shapeParameter, setSurvivalStatus, setActiveRows, setLeafLengthscales, currentVarianceFits | test_sampler.cpp, test_state.cpp, test_marks.cpp, test_model.cpp |
| the tallies | gpFallbackTally, slowCountTally, kDivergence | test-engine-constants.R, test_monotone.cpp, test_sweep_check.cpp |
| a call refused off its shape | setSigma and the setters above | each setter's own test; every one of the ten facets in SC3's test_capabilities.cpp |

Faults the review planted that no C++ test catches, on main's test_facade.cpp either: chain 0 answering for the other in
`currentVarianceFits`, `shapeParameter` and `forestCalibration`; chain 0 alone reached by `setSurvivalStatus`,
`setNumThin`, `setNumThreads`, `setVerbose`, `sampleVarianceForestFromPrior` and `setBinomialCounts`, or counted by
`gpFallbackTally` and `slowCountTally`; and `predict` dropping its category offset.

## Landing note: SC3

Built 2026-12-23 on SC2's branch; the calls made are dec-A659. No draw, message or default moves and dbarts.h is
untouched. The ten facets and [`SamplerCapabilities`](../../src/bartcore/capabilities.hpp) are in a header of their own.
[`SamplerBase`](../../src/bartcore/facade.hpp) holds 74 functions, as counted ahead, and 75 virtuals, `capabilities()`
being two: a sampler's own, and a const one's, whose pointers are to const.

- `Sampler` inherits the facets privately, so nothing outside turns a sampler into a facet but `capabilities()`.
- `supportsForestWeights` and `forestReportingIsDefined` are true exactly where there are amplitudes, on every fixture,
  so the coupling's facet answers both, and `Sampler`'s readers of them are gone; a chain's stay.
- [`setSigma`](../../src/bartcore/chain.hpp) of a chain drops the write where the kind has no residual scale, as it did
  under a variance forest only. Every caller refuses first, so nothing reached it; the rule that a facet is present
  exactly where the engine's own function takes the call would not have held without it.
- `dbarts_sampler_getLatents` answers 0 from the row's `latent`, which test_response_facts.cpp holds to the response.
- [`testFamilies`](../../tests/cpp/test_capabilities.cpp) and its two neighbors write out each fixture's facets, and
  compare every facet with the engine's own function, by its answer and by what is then drawn.
- test-capi.R had no `setSigma` on a sampler with a variance forest (mutant 18) and has one now.

The header stage's facts read this object as built: `usesVarianceForest` is `varianceForest` present, and setSigma's and
getSigmas' statuses are `residualScale` and `varianceForest`; `usesStudentResidual` is the row's.

Run by the builder, each reverted after: mutant 13 (the linter names the line, and tests/cpp does not compile, a short
call being ambiguous); mutant 14 (the five "short spellings" checks); 17 to 20, the amplitude facet keyed on the number
of forests, and the chain's `setSigma` without its new condition (test_capabilities.cpp fails on each); a logistic response
whose `setData` drops the weights (both new binomial checks of test-logistic-weight-swap.R).

## Appendix: the name tests

Counted by `grep -c 'ResponseFamily::\|RF::'`. Main 5e5fab549: chain.hpp 48, facade.hpp 7, sampler.hpp 4, combiner.hpp 1,
R_interface_bartcore.cpp 70, C_interface.cpp 7; 137 (129 in November). The bridge on host-neutral-engine at df6933131:
R_interface_bartcore.cpp 35, bridge_core.cpp 25, sampler_build.cpp 39 and its header 1, C_interface.cpp 7; 107 in place of
77. SC1's base therefore holds 60 + 107 = 167.

The engine's 60 and main's bridge, by function:

| where | references | becomes |
|---|---|---|
| [`Chain`](../../src/bartcore/chain.hpp) single-forest and amplitude constructors, the construction switches | 12 | switches over the kind |
| `sigmaIsFixed_` at both constructors, [`setResidualPrior`](../../src/bartcore/chain.hpp) | 6 | hasResidualScale |
| [`buildVarianceForest`](../../src/bartcore/chain.hpp)'s gate, retired: [`varianceForestIsRefused`](../../src/bartcore/factory.hpp) | 4 | precisionChannelFree |
| [`carriesUnits`](../../src/bartcore/chain.hpp) | 3 | units |
| [`latentScaleAnchor`](../../src/bartcore/chain.hpp), [`derivedForestSdUnit`](../../src/bartcore/chain.hpp), [`rowsForBasisScale`](../../src/bartcore/chain.hpp) | 18 | latentScale |
| [`forestRescaleApplies`](../../src/bartcore/chain.hpp), [`collapsedRescaleApplies`](../../src/bartcore/chain.hpp) | 2 | rescalesLatents, scoresScaledFits |
| the multinomial chain and sampler's logistic, `Chain`'s `family_` member | 3 | the multinomial row, the row pointer |
| retired: [`createConstantLeafSampler`](../../src/bartcore/factory.hpp) | 1 | admitsSinglePrecision |
| retired: [`trialsAreRefused`](../../src/bartcore/factory.hpp) | 1 | takesTrials |
| [`createAmplitudeSampler`](../../src/bartcore/factory.hpp) | 3 | admittedByAmplitudeCoupling |
| [`withResponseFallback`](../../src/bartcore/sampler.hpp) | 3 | units |
| [`sharedLevelShiftApplies`](../../src/bartcore/chain.hpp) | 3 | takesSharedLevelShift |
| [`AmplitudeSpec`](../../src/bartcore/combiner.hpp)'s family default | 1 | kept (a request) |
| [`resolveFamily`](../../src/R_interface_bartcore.cpp), the resid.df request check | 7 | kept (parsing) |
| [`applySurvivalStatus`](../../src/R_interface_bartcore.cpp), the setResponse status and setData refusals | 3 | carriesCensoring |
| [`refusedAmplitudeKindReason`](../../src/sampler_build.cpp), `refusedAmplitudeFamilyReason` before | 6 | admittedByAmplitudeCoupling, wording by kind |
| [`defaultLeafScale`](../../src/sampler_build.cpp) | 6 | a switch over the kind, constants at the reader |
| the creation weights reading, the aft weights refusal, `familyCarriesNoWeights` | 4 | weights |
| [`enforceBinaryWeightPolicy`](../../src/R_interface_bartcore.cpp) | 5 | a switch over the kind, wording kept |
| the nbinom shape and weighted-count caps at creation, setResponse, setData, setWeights | 5 | carriesShape |
| [`requireResolvedSigmaEstimate`](../../src/R_interface_bartcore.cpp), [`sigmaIsPinned`](../../src/bridge_core.cpp), [`fillResidualParameters`](../../src/R_interface_bartcore.cpp) | 6 | hasResidualScale |
| [`hasResponseUnits`](../../src/bridge_core.cpp), `familyHasResponseScale` before, the count family's supplied and stored ranges | 8 | units |
| [`validateResponseSupport`](../../src/R_interface_bartcore.cpp), setData's counts on a binary logistic | 8 | support, takesTrials |
| the single-precision refusal | 1 | admitsSinglePrecision |
| setData's logistic weights restated | 1 | gone: the swap installs them |
| [`responseKindOf`](../../src/R_interface_bartcore.cpp), `supportFamily` before | 7 | a map to the kind |
| `dbarts_sampler_family` (retired: [`dbarts_sampler_family`](../../src/C_interface.cpp)) | 6 | a map from the kind |
| [`dropsUnitWeights`](../../src/R_interface_bartcore.cpp) | 3 | a switch over the kind |
| [`dbarts_sampler_setResponse`](../../src/C_interface.cpp) | 1 | support |

Replaced by record reads 83; kept in switches over the kind 45; parsing and request defaults 8; removed 1.

What the bridge's rework adds, 36 tests in new functions for 6 that leave the parse (`parseSamplerSpecification` 6 to 1,
the single-precision refusal moved whole):

| where | references | becomes |
|---|---|---|
| `SamplerBuild::readFamily` and the member's default | 8 | kept (parsing) |
| `SamplerBuild::readWeights` | 2 | weights, takesTrials |
| `SamplerBuild::readResponse` | 4 | support, carriesShape, carriesCensoring |
| `SamplerBuild::refuseBadPriors`, `fillSpecification` | 4 | hasResidualScale |
| `SamplerBuild::fillOptions` | 11 | hasResidualScale, the global blocks, weights |
| `SamplerBuild::refuseSinglePrecision` | 1 | admitsSinglePrecision |
| `familyCodeOf` | 6 | a map from the kind |

On that base: record reads 99, switches 51, parsing 16, family behavior 1.
