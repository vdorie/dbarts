# Test scaffolding consolidation

Status: LANDED 2026-09-27 (S1 a762ac9c, S2 07297fa8, S3 88be9298, S4 1b65b10f, S5 f2b0f96d, S6 f3fedd2a); see the Landing note.

agent: Sonnet (R and test slices S1-S3, S5), Opus (S4 shifting fold, S6 engine)
rng: neutral, except S4 (shifting: unseeded ordinal and nbinom fits)
window: before the merge (dec-A52, dec-A51)
budget: ~3,300 changed lines over 6 serial slices, about half deletions

## Goal

Tests and benchmarks reach the package through exported functions and
`dbartsSampler` methods. The handle layer in R/bartcore.R keeps only
what production calls (xbart's fold views, the quiet run). The creators
that only tests call are gone, and so is the test-only wrapper file
inst/common/bartcoreHandle.R, except one per-forest tree reader. The
two test hooks on the response base class leave its vtable. The other
test hooks are non-virtual and truly additive, and they stay where they
are.

## Context

- Decision: docs/decisions.md dec-A52 and dec-A51; TODO "test scaffolding
  consolidation". Starting list: VD-H in
  docs/plans/review-2026-08-24/consolidated-report.md. That list is stale:
  four of its handle functions have since moved into
  inst/common/bartcoreHandle.R, and `dataSlotOrNULL`, `Tree::rightChildOf`
  and `Sampler::setCurrentSampleNum` are gone. Everything below was
  re-derived at 7e9e0a71 by parse-token caller counts. Comments were
  excluded. Callers were counted across R/, inst/tinytest, inst/common,
  benchmarks, tools and .github/workflows. An independent critique
  (scafcrit-*.R probes) corrected revision 1, and this revision carries
  its findings.
- The rule, applied strictly. KEEP-ADDITIVE means the helper reaches an
  engine state or a code path that no exported function, method or
  run() channel reaches. "Faster for tests" or "fewer lines" does not
  count. A function with a production caller is PROD, not scaffolding.
  Tests that call a production helper directly (`splitRhat`,
  `channelMeans`, `walkFormulaTerms` and about 40 others) are unit tests
  of production code; no second validation path exists, so they stay.
  So do tests that hand-build a spec and pass it to the exported
  `new("dbartsSampler", control, model, data)`, which is class API.
- A handle is not "the sampler". retired: [`bartcoreSampler`](../../R/bartcore.R)
  (deleted in S4) rebuilds an engine from the sampler's current (control, model, data)
  plus an optional family. It therefore sees any slot a test mutated
  after `dbarts()` ran, which the sampler's own engine never sees.
  Appendix A5 lists every such site (the sweep: every assignment to a
  `$control`, `$model@`, `$data@` slot or a `bartcore.*` attribute,
  and every `family =`, before a creator call). Each site gets its
  public spelling, all of them verified to exist on the installed
  package:
  - aft: `dbarts(x, cbind(time, status), family = "aft")`;
  - leaf scale: `normal(scale = )`, checked through `$getCalibration`;
  - categorical and ordered columns: `factor` and `ordered` columns
    (`varTypes` 1 and 2);
  - cut counts: a per-column `n.cuts` vector on `dbartsControl`;
  - binary families: `family = "logistic"`;
  - test offset: `$setTestOffset(NULL)`.
- Creation seeding: [`makeGenerators`](../../src/sampler_build.cpp)
  draws one R uniform per chain at every unseeded creation, so removing
  a second creation moves the chain seeds.
- Public routes already bitwise (critique-confirmed): retired: [`bartcoreBCFSampler`](../../R/bartcore.R) (deleted in S5) equaled
  `dbarts(forests = list(forest(), forest(basis = ~ factor(z), ...)))`.
  Every creator argument has a `forest()` field. The multinomial
  creators equal `dbarts(x, factor(labels), family = "multinomial")` and
  `dbarts(dbartsData(x, counts = counts), family = "multinomial")`; the
  second spelling was checked on the installed package.
  [`predict.bartMultinomial`](../../R/generics.R) already predicts
  through `object$fit$predict`.

## Constraints

- dbarts.h and src/C_interface.cpp do not change. The response classes
  are all `final`, and no LinkingTo consumer includes an engine header,
  so S6 is not an ABI event.
- The equivalence baselines stay bitwise for bcf-equivalence.R and
  multinomial-equivalence.R. Only S4 re-records, and only equivalence.R's
  `ordinal` and `nbinom` scenarios.
- A slice migrates a file WHOLESALE: every creator, wrapper and handle in
  it. A name is deleted only in a slice after its last caller migrated.
  The slice's first gate is a grep for each name it deletes, which must
  return nothing outside the definition.
- Mapping traps (critique-found):
  - `forest` counts from 0 in the wrappers and from 1 in the methods.
  - `bartcoreSetPredictor(bc, x)` maps to
    `$setPredictor(x, forceUpdate = FALSE)`: the method's own default
    for a whole-matrix update is `forceUpdate = TRUE`.
  - `bartcoreUpdatePredictor(bc, x, cols)` maps to
    `$setPredictor(x, cols)` (both default FALSE).
- Out of scope: [`bartcore_runWithCallback`](../../src/R_interface_bartcore.cpp),
  which has no caller but is kept by the per-draw-callbacks design; the
  inst/common fixtures; the production `bartcoreSampler*` delegates.

## Steps (serial slices, each leaving a green tree)

A/B protocol (S1-S3). Before editing a site whose creator or spelling
changes, run the old and new routes side by side in a scratch script
with the same `set.seed` placement, and require `identical()` on every
recorded channel.
- For an exact-gate benchmark, which is statistical, the criterion is
  instead the same `$getCalibration` row and the same data coding
  (`data@varTypes`, `data@n.cuts`, cut points), followed by a gate
  pass.
- A test site with no bitwise public spelling is not re-recorded. It
  becomes KEEP-ADDITIVE on a raw `.Call` if it reaches something named
  in A5, or it is dropped.
- A check that becomes vacuous under the fold is rewritten against the
  public spelling, not kept. Example: "uncensored aft equals gaussian"
  is identical by construction once the handle's family is lost
  (scafcrit-aft.R).

S1. BCF-centered files (R only; neutral). No deletion.
  The tinytest files are test-bcf.R, test-bcf-creation.R,
  test-bcf-family.R, test-bcf-mutation-pins.R,
  test-bcf-zero-multiplier.R, test-blocks.R, test-interactions.R,
  test-forest-weights.R (also its multinomial creator and handle),
  test-multi-forest-seam.R (the same) and test-bcf-r5-surface.R. The
  benchmarks are bcf-equivalence.R, bcf-exact.R, bcf-exact-weak.R,
  bcf-exact-restricted.R and bcf-latent-exact.R.
  - Benchmarks create the public sampler right after their existing
    engine `set.seed`.
  - test-bcf-creation.R's public-vs-internal oracle and its
    unseeded-differs block are deleted as vacuous.
  - test-bcf-family.R's creator-family checks (`family = "logistic"`
    on the creator) move to `dbarts(..., family = "logistic")`.
  - Per-forest tree reads (forest > 0) use `forestTrees()` (A2), which
    this slice adds to inst/common/bartcoreHandle.R.
  ~800 lines.
  Gates: full tinytest; bcf-equivalence.R compare --bitwise on the
  reference build (count the identical-draws lines: all scenarios, no
  |z|); exact-gates quick for the four bcf gates.

S2. Multinomial-centered files (R only; neutral). No deletion.
  The tinytest files are test-multinomial-surface.R,
  test-multinomial-category-offset.R and
  test-multinomial-test-offset.R (both also use the BCF creator and a
  handle), test-multinomial-counts-mutation.R (the same),
  test-calibration-creation.R, test-calibration-midchain.R,
  test-composition-sequences.R, test-fits-without-offset.R,
  test-forest-basis-r5.R and test-bcf-reporting.R. The benchmarks are
  multinomial-equivalence.R, multinomial-exact.R (its
  `family = "logistic"` host and varTypes flip, A5),
  composition-matrix.R and sbc.R (its BCF and multinomial arms).
  Handle-level refusals that the methods now raise R-side are pinned by
  their R message.
  test-forest-basis-r5.R edits `attr(control, "bartcore.forests")$params`
  before calling `new()`. Re-spell that through `forest(sd = ,
  amplitude.prior.variance = )` if the A/B holds; otherwise keep it and
  name it in A5.
  ~650 lines.
  Gates: full tinytest; multinomial-equivalence.R compare --bitwise on
  the reference build; exact-gates quick for multinomial-exact.R.

S3. Single-forest files (R only; neutral in tests). No deletion.
  The tinytest files are test-bartcore.R, test-aft.R,
  test-aft-heteroscedastic.R, test-active-rows-pins.R (also its count
  creator), test-bartcore-keepfits.R, test-data-handle.R,
  test-sparse-factor.R, test-linear-leaves.R, test-gp-leaves.R,
  test-prior-init-composed-distribution.R, test-proposal-probs.R,
  test-sampler-bridge-errors.R and test-engine-constants.R, plus
  leafPriorChecks.R. The benchmarks are aft-exact.R, aft-hetero-pit.R,
  categorical-exact.R, logistic-reference.R, t-exact.R, negbin-exact.R
  and ordinal-exact.R.
  - Every A5 site takes its public spelling under the A/B protocol.
  - test-bartcore.R's bridge family refusals (`"cauchit"`, `"logistic"`
    on a continuous response) move to `dbarts(family = )` and pin the
    R-side message.
  - test-data-handle.R keeps its view handles, which are PROD. Its
    oracle becomes `set.seed(7); ref <- dbarts(...)`. Its view-mutation
    refusal blocks follow the A3 rule, because no production path
    mutates a view.
  - Files where `sampler` and `bartcoreSampler(sampler)` were created
    with no `set.seed` between now consume fewer uniforms. No migrated
    file hardcodes draws, but each is replayed whole.
  ~800 lines.
  Gates: full tinytest; exact-gates quick for the seven benchmarks.

S4. Production folds (R; shifting for unseeded ordinal and nbinom fits).
  - `bart2Ordinal` and `bart2Negbin` run the sampler's own engine, and
    the `bartcoreSampler` plus `$adoptPointer` second creation goes.
    Ordinal calls `sampler$run(n.burn, n.samples, updateState = FALSE)`.
    The nbinom per-sample loop keeps `bartcoreRun` on
    `list(ptr = sampler$getPointer())`, for its summed, once-per-fit GP
    warning.
  - The `bartcoreRun` sites in `bart2Multinomial` and
    `bart2MultinomialCounts` become `sampler$run(...,
    updateState = FALSE)`, and the manual `warnOnGPFallback` goes.
    keepFits is guaranteed TRUE there by the earlier refusal.
  - `predict.bartOrdinal` and `predict.bartNegbin` call
    `object$fit$predict(newdata, offset, n.threads)`. For negbin this
    changes scalar-offset handling: `$predict` recycles a length-1
    offset, and treats a lone `NA` as no offset, where
    `bartcorePredict` did neither. Pin both behaviors in
    test-negbin*.R and state them in `predict.bart`'s Rd, where the
    offset is documented. No NEWS entry: never on main.
  - Delete `bartcoreSampler`, `bartcorePredict`, the `bartcorePredict`
    alias in inst/common/bartcoreHandle.R, and the RC method
    `adoptPointer`, with its sentence in man/dbartsSampler-class.Rd
    (`getPointer`'s paragraph and the `reapply*` "called only from"
    list) and its entry and header comment in test-host-shell-pins.R's
    method census.
  Seeded fits are bitwise unchanged; prove that first on both families.
  Unseeded fits change their draws but not the posterior. ~350 lines.
  Gates (shifting): full tinytest, with RNG-locked snapshots replayed
  per whole file; tests/cpp; tools/check-rc-codoc.R. Re-record
  equivalence.R and diff against the old baseline: only `ordinal` and
  `nbinom` may move, because every fit is seeded at `set.seed(seed)`.
  Run z-mode compare against the old baseline. P17 oracle for the
  MANIFEST row: ordinal-exact.R and negbin-exact.R full-mode reruns,
  with their gaps recorded.

S5. Test-only creators, wrappers and bypass tests (R + bridge; neutral).
  - Delete `bartcoreBCFSampler`, `bartcoreMultinomialSampler`,
    `bartcoreMultinomialCountSampler`, `bartcoreMultinomialDataSampler`
    and `validateCategoryTestOffset`.
  - Delete retired: [`bartcore_createBCF`](../../src/R_interface_bartcore.cpp)
    and its only callee `createBCFHolder` (about 110 lines), with the
    registration and declaration. `applyAmplitudeSpec` stays; the
    public route uses it.
  - Trim inst/common/bartcoreHandle.R to `forestTrees()`.
  - Apply A3 to the direct `.Call` sites. A block moves to the method
    if the method raises the same refusal. It moves to test-capi.R if
    C_interface.cpp reaches the same guard (the `refuseMultiForest*`
    family is shared). It stays raw only for a memory-safety backstop.
    Otherwise it is dropped.
  - From the multinomial review: setTestOffset's "no off-sample basis"
    raw pin is a drop candidate (the guard is pinned through $predict
    and $setTestPredictor, and it is not memory safety); the bridge's
    setCalibration wordings, "forests carry amplitudes", "requires a
    multinomial" and the keepTrees caveat are unreachable from R (the
    R methods refuse first and the C API has no setter): collapse each
    to one message and drop their raw pins. The sbc.R BCF and
    multinomial arms must be off the internal creators before this
    slice deletes them.
  - Retire or re-point the doc cites (Verification).
  ~550 lines, mostly deletion.
  Gates: `R CMD INSTALL --preclean`; full tinytest; tests/cpp;
  lint_package; check-doc-freshness.

S6. Engine: the two response-base virtuals, plus small deletions
  (engine; neutral). Agent-made, recorded as such: the orchestrator
  adjudicated the engine scope under VD's "leave the internal functions
  when they're truly additive". Only the two virtuals shape a production
  vtable, so only they move. The non-virtual accessors (Appendix A4)
  have no vtable or layout effect and stay where they are.
  - `ResponseModel::varianceSurfaceForTesting` and
    `ResponseModel::sigmaDegreesOfFreedomForTesting` leave the base
    class. The overrides on the `final` classes `GaussianResponse` and
    `AFTResponse` lose `override` and become plain members.
  - `Chain::installedVarianceSurfaceForTesting` and
    `Chain::sigmaDegreesOfFreedomForTesting` `dynamic_cast`
    `response_.get()` to those two classes, returning null or 0 for
    every other family, as the base defaults did.
  - This beat the friend-struct route of revision 1, which moved about
    30 hook bodies into a new test header for no vtable gain; this
    route is about 40 lines.
  Small deletions in the same slice:
  - `Sampler::varianceTreeForTesting`: its test uses the public
    `chain(c).varianceTree(j)`.
  - `TResponse::estimatesResidualDfForTesting` and
    `NBResponse::estimatesDispersionForTesting`: their tests check
    behavior instead (nu or r fixed across sweeps under a fixed spec,
    moving under a grid).
  - `Chain::setLevelGibbsForTesting`: the orchestrator's note said "no
    callers", but it has one, test_sampler.cpp's
    testLevelGibbsAutomatic. That test builds its samplers with
    `SamplerOptions::levelGibbs` at construction.
  - The `Chain::totalFits()` and `totalFitsInForest` sites that hold a
    sampler move to [`forestTotalFits`](../../src/bartcore/facade.hpp).
    The accessors stay for bare-chain sites (non-virtual).
  Update docs/design/aft-status-setter.md
  (`GaussianResponse::sigmaDegreesOfFreedomForTesting`, which still
  resolves but whose sentence says "virtual") and
  docs/design/negative-binomial.md
  (`TResponse::estimatesResidualDfForTesting`, which is deleted and so
  becomes `retired:`). ~250 lines.
  Gates: `R CMD INSTALL --preclean`; `make clean && make` in tests/cpp;
  tests/cpp plain and under ASan/UBSan; full tinytest; the three
  bitwise equivalence compares on the reference build; the four
  seeded-drift snapshot files.

Ordering: S1, S2 and S3 in any order but serial, since each has to
leave a green tree. Then S4, which needs S3 because `bartcoreSampler`
and `bartcorePredict` callers must be gone. Then S5, which needs S1-S4.
S6 is file-disjoint (src/bartcore, tests/cpp, and the two docs above,
which no R slice touches) and may run in a parallel worktree, stacking
after S5 by rebase with one merged-tree battery.

## Verification

- `R CMD INSTALL --preclean -l <lib> .` for S5 and S6, and a plain
  install otherwise. Check provenance with `dbarts:::buildInfo()$mode`.
- `tinytest::test_package("dbarts")` against the slice's library.
  Warnings are counted with `withCallingHandlers` where `$run` now warns
  on GP fallback and `bartcoreRun` did not (test-gp-leaves.R,
  test-engine-constants.R).
- `Rscript -e 'lintr::lint_package()' && air format --check . &&
  Rscript tools/check-rc-codoc.R . && Rscript tools/check-win-drift.R . &&
  Rscript tools/check-doc-freshness.R .`, each on its own exit status.
  Deleted-symbol cites become `retired:` in the slice that deletes them.
  - S4: docs/architecture.md, docs/design/threaded-predict.md,
    docs/plans/predict-surface.md.
  - S5: docs/design/bcf.md, docs/design/multinomial.md,
    docs/design/multinomial-mutation-arc.md,
    docs/design/public-surface.md,
    docs/design/core-generalization.md,
    docs/design/bart-as-a-component.md,
    docs/plans/bcf-latent-evidence.md.
- Per-slice deletion grep:
  `grep -rnw <name> R inst benchmarks src tests man docs`, which must be
  empty except for `retired:` cites.
- After S5: `grep -rn "dbarts:::bartcore" inst benchmarks` shows only
  the PROD handle functions xbart uses (`bartcoreDataHandle`,
  `bartcoreSamplerFromHandle`, `bartcoreSetModel`, `bartcoreRun`).

## Budget and risk

S1 ~800, S2 ~650, S3 ~800, S4 ~350 plus the re-record, S5 ~550, S6 ~250.
Six implementer runs, each with a second-reader diff review. S4 adds
one full-mode exact-gate pair.

1. A handle site whose engine differs from the sampler's (A5) is
   silently folded to the sampler. The fold then passes a check that has
   become vacuous. The A5 table is the list, and the reviewer checks
   each row against its A/B record.
2. A public route is not bitwise for some scenario. The A/B catches it
   before deletion. The fix is the spelling, never a re-record.
3. Mapping traps: forest indexing, and `forceUpdate` defaults. The
   reviewer diffs every `forest` and `forceUpdate` argument.
4. Method-side mirroring (`$setPredictor` updates data@x; `$setData`
   re-installs the mask) changes what a test sees. A test that relied on
   the engine and the R object diverging tested an unreachable state;
   rewrite it or drop it under A3.
5. GP-fallback warnings fire on migrated `run` calls.
6. S4's baseline push cancels an in-flight exact-gates run. Push the
   records separately.
7. S6 changes virtuals in model.hpp. A stale object bus-errors, so use
   `--preclean` and `make clean`.

## Decisions

D1, settled as an agent-made call (2026-09-26; recorded in
docs/decisions.md section A for the maintainer's mark): `$getTrees`
always reads forest 1, so a BCF treatment forest's trees and a
multinomial fit's categories after the first are unreachable from R.
The test-only `forestTrees(sampler, forest, ...)` stays, as truly
additive under the maintainer's rule, and TODO's
sampler-gettrees-forest door holds a public `forest =` for after the
merge. The alternative, adding it now (about 60 lines plus Rd), widens
the surface before the merge.

## Appendix A1. R/bartcore.R and other package-internal R

R = production occurrences outside the definition; tt, cm, bn =
tinytest, inst/common and benchmark files.

| function | R | tt | cm | bn | verdict |
|---|---|---|---|---|---|
| samplerCarriesAmplitudes, refuseAmplitudeMutation, samplerCarriesCounts, refuseCountsMutation, requireCountsCapability | dbarts.R, bartcore.R | 0-1 | 0 | 0 | PROD |
| bartcoreSamplerSetCounts, -SetCategoryOffset, -SetCategoryTestOffset, -Run, -SetPredictor, -SetResponse, -SetOffset, -SetData, -SetCutPoints, -SetTestPredictor | dbarts.R (method bodies) | 0-1 | 0 | 0 | PROD |
| validateCallback, warnOnGPFallback, resolveColumnIndex, resolveForestIndex, bartcoreNumForests, refuseMultiForestWarmStart | bart.R, xbart.R, dbarts.R | 0 | 0 | 0 | PROD |
| asCountMatrix, validateCategoryOffset | data.R, generics.R | 0 | 1 | 0 | PROD |
| bartcoreSampler | bart.R (ordinal, nbinom double creation) | 13 | 1 | 8 | FOLD -> the sampler's own engine, with A5 sites re-spelled (S1-S3); DELETE in S4 |
| bartcoreBCFSampler | none | 12 | 0 | 6 | FOLD -> `dbarts(forests = list(forest(...), forest(basis = ~ factor(z), ...)))` (S1-S2); DELETE in S5 |
| bartcoreMultinomialSampler | none | 11 | 0 | 4 | FOLD -> `dbarts(x, factor(labels), family = "multinomial")`; DELETE in S5 |
| bartcoreMultinomialCountSampler | none | 5 | 0 | 2 | FOLD -> `dbarts(dbartsData(x, counts = ), family = "multinomial")`; DELETE in S5 |
| bartcoreMultinomialDataSampler, validateCategoryTestOffset | only the two above | 0 | 0 | 0 | DELETE (S5) |
| bartcorePredict | generics.R (predict.bartOrdinal, predict.bartNegbin) | 6 | 1 (alias) | 0 | FOLD -> `$predict` (S4) |
| bartcoreRun | bart.R, xbart.R | 19 | 2 | 15 | PROD for xbart's views and the quiet nbinom loop; bart.R's multinomial and ordinal sites FOLD -> `$run` (S4); test callers -> `$run` |
| bartcoreDataHandle, bartcoreSamplerFromHandle | xbart.R | 2-3 | 1 | 0 | PROD; their view tests are KEEP-ADDITIVE, since a fold view's draws are what xbart never returns |
| bartcoreSetModel | xbart.R | 3 | 1 | 0 | PROD; test callers -> `$setModel` |
| dbartsSampler$adoptPointer | bart.R (the double creations) | 1 (census) | 0 | 0 | DELETE (S4), with the Rd sentence and the census entry |
| buildInfo | none | 5 | 0 | 0 (tools 1, gh 2) | KEEP-ADDITIVE: build mode and SIMD level, read by CI and the reviewer checklist |

## Appendix A2. inst/common/bartcoreHandle.R wrappers

All 29 are test and benchmark only. They go in S5, except `forestTrees()`; the `bartcorePredict` alias goes in S4.

| wrapper | tt / bn files | verdict |
|---|---|---|
| bartcoreSetCounts, -SetCategoryOffset, -SetCategoryTestOffset | 2/1, 1/1, 1/1 | FOLD -> `$setCounts`, `$setCategoryOffset`, `$setCategoryTestOffset` |
| bartcoreSetForestBasis, -SetForestWeights | 4/1, 2/0 | FOLD -> `$setForestBasis`, `$setForestWeights` (forest + 1) |
| bartcoreForestAmplitudes, -ForestFits, -ForestVariableCounts | 8/5, 10/8, 7/2 | FOLD -> `$getForestAmplitudes`, `$getForestFits`, `$getForestVariableCounts` (forest + 1) |
| bartcoreFitsWithoutOffset, -ForestCalibration, -SetForestPriorScale | 1/0, 2/0, 1/0 | FOLD -> `$getFitsWithoutOffset`, `$getCalibration`, `$setCalibration` |
| bartcoreSetOffset, -SetResponse, -SetActiveRows, -SetWeights, -SetTestOffset, -SetData, -SetTestPredictor | 5, 7, 1, 3, 4, 7, 6 | FOLD -> the same-named methods |
| bartcoreSetPredictor, -UpdatePredictor, -UpdatePredictorPerObservation | 6, 3, 5 | FOLD -> `$setPredictor(x, forceUpdate = FALSE)` (the method defaults to TRUE for a whole matrix; scafcrit-txn.R), `$setPredictor(x, column)`, `$setPredictor(x, column, forceUpdate = "partial")` |
| bartcoreUpdatePredictorPerObservationJointly | 2/0 | FOLD -> exported `updatePredictorPerObservationJointly()` |
| bartcoreSetCutPoints, -GetLatents, -StoreState, -SetState | 3, 2/1, 10/3, 6/1 | FOLD -> `$setCutPoints`, `$getLatents`, `$storeState`/`$state`, `$setState` |
| bartcorePredictPerForest | 0 | DELETE (duplicates `$predictForests`; no caller) |
| bartcoreGetTrees, forest = 0 | 8/0 | FOLD -> `$getTrees(..., current = )` |
| bartcoreGetTrees, forest > 0 | 6 files | KEEP-ADDITIVE as `forestTrees(sampler, forest, ...)`, calling `C_dbarts_bartcore_getTrees` on `sampler$getPointer()`. No method reads a non-first forest's trees (D1) |
| aliases bartcoreSetModel, bartcoreRun, bartcorePredict | - | go with the file |

## Appendix A3. Direct .Call sites in tests and benchmarks

| entry | files | verdict |
|---|---|---|
| lastPredictPartition, lastTestFitPartition, columnStorageIsSparse | test-engine-constants.R, test-generics-multithreaded.R | KEEP-ADDITIVE: they record which routing path ran, and the results are bitwise identical by design, so nothing else can tell the paths apart |
| setPredictParallelCutoff | test-generics-multithreaded.R, constant-predict-parallel-cutoff.R | KEEP-ADDITIVE: the constant's own tuning benchmark must vary it |
| setSIMDInstructionSet, getMaxSIMDInstructionSet | test-simd.R, test-build-info.R, check-standard.yaml | KEEP-ADDITIVE: the only way to run each SIMD kernel level in the R-loaded build |
| isValidPointer | test-binary-weight-mask.R, test-capi.R, test-sampler-state-format.R | KEEP-ADDITIVE: pointer death after serialize is not observable through a method, because `$getPointer` re-creates |
| assignInPlace | test-assignInPlace-bounds.R | KEEP: memory-safety bounds guard on a production utility |
| setForestWeights, setWeights, installForests, setPredictor, setCounts, setCategoryOffset, setCategoryTestOffset, setTestPredictorAndOffset, predict, create | test-forest-weights-r5.R, test-sampler-errors.R, test-multiforest-warmstart-refusal.R, test-mutate-sparse-valued.R, test-multinomial-*.R, test-predict-sparse.R, test-predict-code-channel.R, test-sum-to-one-tolerance.R, test-sampler-bridge-errors.R | S5 rule, per block: move to the method; else to test-capi.R where C_interface.cpp shares the guard (the `refuseMultiForest*` family is shared); else keep only a memory-safety backstop (for example negative counts, which allocate about 1.8e19); else drop |
| sampleTreesFromPrior, sampleNodeParametersFromPrior, getForestFits, storeState (sbc.R, test-active-rows-pins.R, test-bcf-mutation-pins.R) | 3 | FOLD -> methods |
| makeModelMatrixFromDataFrame (sparse-indicator-cutoff.R) | 1 | FOLD -> exported `makeModelMatrixFromDataFrame()` |

## Appendix A4. Engine test-only accessors

None has a production caller (grep-proved), and all ship. Verdicts
follow the orchestrator's adjudication (S6): only a virtual moves.

| hook (class) | verdict | where / folds to |
|---|---|---|
| varianceSurfaceForTesting, sigmaDegreesOfFreedomForTesting (ResponseModel, virtual; GaussianResponse, AFTResponse overrides) | KEEP-ADDITIVE (installed-surface pointer identity; the nu_0 + #{w > 0} df), off the vtable | S6: plain members of the two `final` classes; Chain's forwarders `dynamic_cast` |
| Chain::installedVarianceSurfaceForTesting, Chain::sigmaDegreesOfFreedomForTesting | KEEP (forwarders) | S6: body becomes the cast |
| Sampler::varianceTreeForTesting | DELETE | S6: public chain(c).varianceTree(j) |
| TResponse::estimatesResidualDfForTesting, NBResponse::estimatesDispersionForTesting | DELETE | S6: behavioral checks |
| Chain::setLevelGibbsForTesting | DELETE (one caller, testLevelGibbsAutomatic) | S6: SamplerOptions::levelGibbs at construction |
| Chain::totalFits, totalFitsInForest (unsuffixed, "consistency read for tests") | FOLD where a sampler is held | S6: SamplerBase::forestTotalFits; stays for bare-chain sites |
| Chain: leafOf, leafOfStale, residual, workingResponse, varianceFactors, varianceLeaf, accountStrandedLeafKStats, drawLevelShift, muByTree, fusedSuffstatRuns, checkFusedSuffstatAgainstStock (+ FusedSuffstatCheck), treeFits, forestTreeFits | KEEP-ADDITIVE, in place (non-virtual): internal caches, per-tree fits, and the states the distributional tests build | - |
| OrdinalResponse: ordinalThresholdLogAcceptance, computeScales, updateOrdinalThresholds, drawLatents; NBResponse: dispersionKernel, collapsedStatistic; NBDispersionPrior::kernelValue | KEEP-ADDITIVE, in place: kernel-level conditionals | - |
| ColumnStore: testColumnIsSparseForTesting, testSparseColumnForTesting | KEEP-ADDITIVE, in place | - |
| LinearGaussianLeaf::statisticsCacheResidentBytes (test_model.cpp only; unlisted in rev 1) | KEEP-ADDITIVE, in place: the crossproduct cache's resident capacity, which no read exposes | - |
| globals testFitPartition, predictPartition + bridge lastTestFitPartition, lastPredictPartition, setPredictParallelCutoff, columnStorageIsSparse | KEEP-ADDITIVE, in place (A3). Cost: relaxed atomic stores per test-row routing, and an O(slabs) fill per predict | - |
| bridge setSIMDInstructionSet, getMaxSIMDInstructionSet | KEEP-ADDITIVE (A3) | - |
| bridge bartcore_createBCF + createBCFHolder | DELETE | S5 |
| bridge bartcore_runWithCallback | out of scope | - |
| Chain::fusedSuffstatRuns_ member | stays: one non-atomic increment per fused tree-sweep | - |

The Chain, response-model, leaf-model and ColumnStore rows above were
superseded by the engine test peer step (dec-A81): see
[Landing](#landing). The global and bridge rows are unchanged.

## Appendix A5. Handle sites whose engine differs from the sampler's

The sweep covered every assignment to a `$control`, `$model@` or
`$data@` slot or a `bartcore.*` attribute, and every `family =`, before
a creator call. Each row is migrated under the A/B protocol in its
slice. Rows marked (gate) are statistical: they need matching
calibration and coding, then a pass.

| file | what the handle saw | public spelling | slice |
|---|---|---|---|
| test-aft.R, test-aft-heteroscedastic.R, test-active-rows-pins.R | gaussian host + `attr(ctrl, "bartcore.survival")` + `family = "aft"` | `dbarts(x, cbind(exp(log.t), status), family = "aft")`; A/B, since exp/log may not round-trip bitwise; "uncensored aft == gaussian" is re-stated against it | S3 |
| aft-exact.R, aft-hetero-pit.R (gate) | the same, plus `model@node.scale <-` (aft-exact) | aft two-column response + `normal(scale = )` matching `$getCalibration` | S3 |
| t-exact.R (gate) | `model@node.scale <-` | `normal(scale = )` | S3 |
| logistic-reference.R (gate) | `model@node.scale <-`, `data@offset.test <- NULL`, `family = family` | `dbarts(family = family, node.prior = normal(scale = ))`, `$setTestOffset(NULL)` | S3 |
| categorical-exact.R (gate) | `data@varTypes[1] <- 1L` or `2L`, `n.cuts[1] <-`, `offset.test <- NULL` | a `factor` or `ordered` column; per-column `dbartsControl(n.cuts = )`; `$setTestOffset(NULL)` | S3 |
| negbin-exact.R, ordinal-exact.R (gate) | `data@varTypes[1] <- 1L` + `family = "nbinom"` or `"ordinal"` | factor column + `dbarts(family = )` | S3 |
| multinomial-exact.R (gate) | `family = "logistic"` host; `data@varTypes[1] <- 1L` | `dbarts(family = "logistic")`; factor column | S2 |
| test-bartcore.R | `data@varTypes[1] <- 1L` on four hosts (category fits, bad codes, wide, over-cap); `family = "cauchit"` and `"logistic"` refusals | factor columns, with the bad-code and over-cap refusals pinned at `dbartsData`; family refusals pinned at `dbarts(family = )` | S3 |
| test-bcf-family.R | `family = "logistic"` on the BCF creator | `dbarts(forests = , family = "logistic")` | S1 |
| test-forest-basis-r5.R | `attr(control, "bartcore.forests")$params` edited before `new()` | `forest(sd = , amplitude.prior.variance = )` if bitwise; else KEEP (it reaches a raw param slot) | S2 |
| test-data-handle.R, leafPriorChecks.R | `data@n.cuts`, `model@node.prior` edited before PROD view creation | unchanged (PROD handle) | - |

## Landing

Slice S1 LANDED 2026-09-27 (a762ac9c): all ten BCF-centered tinytest files
(test-bcf.R, test-bcf-creation.R, test-bcf-family.R,
test-bcf-mutation-pins.R, test-bcf-zero-multiplier.R, test-blocks.R,
test-interactions.R, test-forest-weights.R, test-multi-forest-seam.R,
test-bcf-r5-surface.R) and all five BCF benchmarks
(bcf-equivalence.R, bcf-exact.R, bcf-exact-weak.R, bcf-exact-restricted.R,
bcf-latent-exact.R)
migrated off `dbarts:::bartcoreBCFSampler` and the
inst/common/bartcoreHandle.R wrappers, onto
`dbarts(forests = list(forest(), forest(basis = ~ factor(z), ...)))`
and the `dbartsSampler` methods. `forestTrees()` added to
inst/common/bartcoreHandle.R (KEEP-ADDITIVE, Appendix A2, decision D1).
No production R or C++ change.

Dropped as vacuous, per the Steps rule: test-bcf-creation.R's
public-vs-internal oracle (the positive-half comparison against
`internalSampler`), its unseeded-differs arm, and its pinned-amplitude
internal comparison (restated instead as a public-only glue check,
matching test-bcf.R's `bcFixed` pin); test-bcf-r5-surface.R's
low-level-vs-method comparison (both sides call the same `.Call`);
test-bcf-family.R's internal-creator calibration-anchor
section (duplicate of the public probit/logistic checks earlier in the
same file). Restated rather than dropped: test-bcf.R's all-zero-column
`setForestBasis` probe, which `$setForestBasis` now refuses
(`validateForestBases`) and which is pinned as that refusal; and its
`moderators = NULL` neutrality check, vacuous on either route (the
default is NULL), now `vars = colnames(x.mod)` against the omitted
default.

bcf-exact-restricted.R needed a per-column `n.cuts` (`c(2, 1)`) so
the uniform grid put one cut between each pair of adjacent cells, and
the public multi-forest route refuses per-column `n.cuts`. That
refusal is a guard, not an engine limit: the amplitude sampler's
constructor passes per-column caps to `ColumnStore::build` as the
single-forest one does (TODO multiforest-per-column-ncuts). The gate
migrated instead through the quantile grid (`useQuantiles = TRUE`,
scalar `n.cuts = 2`), which cuts at the midpoints of adjacent observed
values: the same partitions and per-column cut counts, so the exact
oracle is unchanged. Against the internal route: identical
`$getCalibration` rows for both forests, identical `varTypes`, and
bitwise-identical draws over 1200 sweeps at matched seed placement
(`data@n.cuts` reads `c(2, 2)` where the internal route read `c(2, 1)`;
the grid built from it is the same). quick and full mode pass.

Traps found beyond the plan's own list: `$setPredictor(x, forceUpdate =
TRUE)` suppresses its return value where the low-level route always
returned the logical; `$setData`/`$setModel`/`$setResponse(updateScale =
TRUE)`/`$setOffset(updateScale = TRUE)` on an amplitude-carrying sampler
refuse R-side (`refuseAmplitudeMutation`) before the bridge's generic
wording, except `updateScale = NA`, uncaught by the R-side `isTRUE()`
check, which still reaches the bridge unchanged; `$setForestWeights`'s
own length and multinomial-refusal wording differ from the bridge's;
`$setTestOffset`'s "test matrix is NULL" precondition fires before the
bridge's "have no off-sample basis" wording on a sampler with no test
predictor at all; `updatePredictorPerObservationJointly()` needs column
names on the shared design even for a single sampler.

Gates: full tinytest (shipped) 9222/9222; bcf-equivalence.R
`--bitwise` on the reference build, 15/15 scenarios identical (no
`max |z|` line), against benchmarks/baselines/bcf-equivalence-d49e2103.rds
- confirmed also in FULL (non-quick) mode, since every scenario places
`set.seed()` immediately before its (now single) creation call, matching
the exact stream position the old two-creation code left it at; exact-gates
quick for bcf-exact.R, bcf-exact-weak.R, bcf-exact-restricted.R
and bcf-latent-exact.R, all OK; `lintr::lint_package()` clean;
`air format --check .` clean; `tools/check-doc-freshness.R` OK (one stale
quoted-fragment cite in docs/plans/forest-cache-drift.md repointed to the
respelled test-bcf.R line).

Slice S2 LANDED 2026-09-27 (07297fa8), in one commit with the second part below. Eight of the ten tinytest files
migrated off `dbarts:::bartcoreMultinomialSampler`/
`-MultinomialCountSampler` and the inst/common/bartcoreHandle.R wrappers,
onto `dbarts(x, factor(labels), family = "multinomial")` /
`dbarts(dbartsData(x, counts = ), family = "multinomial")` and the
`dbartsSampler` methods: test-multinomial-surface.R,
test-multinomial-category-offset.R, test-multinomial-test-offset.R,
test-multinomial-counts-mutation.R, test-calibration-creation.R,
test-calibration-midchain.R, test-composition-sequences.R and
test-fits-without-offset.R. Budget (~650) reached 1.5x at these eight;
test-forest-basis-r5.R, test-bcf-reporting.R and the four benchmarks
(multinomial-equivalence.R, multinomial-exact.R, composition-matrix.R,
sbc.R) are UNMIGRATED - they still call the internal creators, which no
production code touched and which stay in place either way (no deletion
at this slice), so the suite is green regardless and a follow-on run can
finish the file list.

Dropped as vacuous or no longer reachable, per the Steps rule:
test-multinomial-surface.R's public-vs-internal "reproduction gate" itself
is KEPT (not vacuous - it still checks bart()'s own translation layer
against an independently-built `dbarts()` call, unlike the BCF
public-vs-internal oracle S1 dropped, where both sides were the identical
public spelling), but its internal creator's own K-vs-label-range guard
("label out of range") has no analog once K is always `nlevels(factor())`,
so it was dropped rather than restated; test-calibration-creation.R's
internal-constructor calibration check (`bartcoreMultinomialSampler(host,
labels, K = 3L)`, "softmax calibration map") is dropped as redundant with
the very next assertion in the same file, which already reaches the same
fact ("a named 'prior.scale'") through `bart(family = "multinomial")`;
test-fits-without-offset.R's multinomial cell drops its "keepTrees" caveat
line (bridge-only, unreachable once the R5 method's own
`refuseCountsMutation` intercepts first). Also dropped, under A3's rule
applied early: the raw `.Call` twins of refusals the methods now raise
R-side first - the bridge's category-offset shape, type and finiteness
checks (test-multinomial-category-offset.R and
test-multinomial-test-offset.R), its duplicate predict offset-shape pins,
its setCounts type and empty-row checks, and the internal count
creator's own creation-time test-offset refusal. Restored by the second
reader: the bridge's negative and NA setCounts pins (A3's named
memory-safety backstop) and `$setTestPredictor(NULL)` under a resident
category test offset, the public route to that entry's removal branch.
Net across the eight files: 17 dropped, 3 restored.

Coverage gaps found beyond the two the S1 reviewer flagged (both closed):
the bridge's `refuseMultiForestMutation` backstop on setData/setModel has
no public route on EITHER multi-forest kind - a multinomial sampler's own
`$setData`/`$setModel` refuse R-side via `refuseCountsMutation` first, as a
BCF sampler's do via `refuseAmplitudeMutation` (test-bcf-mutation-pins.R) -
so test-multinomial-counts-mutation.R now carries the one raw-pointer
`.Call` pin for it (KEEP-ADDITIVE per A3); the bridge's "no off-sample
basis" refusal on setTestOffset is likewise unreachable - a BCF sampler can
never carry test data through the public route at all (multi-forest
creation refuses `test =`), so `$setTestOffset`'s own "test matrix is
NULL" precondition always fires first - pinned the same way, same file.
Two more of the same shape were found and NOT pinned, being outside the
two flagged items: the bridge's two-forest-vs-generic "calibration map"
wording split in test-calibration-midchain.R (already an intentional raw
probe predating this slice, left as is) and multinomial creation's own
"do not support a flat offset" bridge wording (test-multinomial-surface.R),
respelled instead against the public route's own R-side wording
("softmax's own null direction"), reachable by building the count-matrix
data object directly with a flat offset already on it.

Traps found beyond the plan's own list: a multi-forest (BCF or multinomial)
sampler cannot carry `test =` at creation through the public route at all
("a treatment forest does not support test predictors"), where the old
internal BCF creator took a host that already carried one; `$run()` reads
`control@keepFits` (default TRUE, matching `bartcoreRun`'s hardcoded TRUE)
and calls `warnOnGPFallback` itself, where `bartcoreRun` did neither (no
GP leaves in any migrated file, so neutral here); installing a category
offset via `$setCategoryOffset` after creation is bitwise the same engine
as baking it into `data@offset.category` before creation, verified by A/B
on every scenario (plain, with test data, with a category offset, for both
the label and grouped-count response forms).

Gates: full tinytest (shipped) 9207/9207 (9222 minus 15 dropped per the
paragraph above, across the eight migrated files); multinomial-equivalence.R
`--bitwise` on the reference build, 11/11 scenarios identical (no `max |z|`
line), against benchmarks/baselines/multinomial-equivalence-80b1c8d4.rds;
bcf-equivalence.R `--bitwise` on the reference build, 15/15 identical,
against bcf-equivalence-d49e2103.rds (unaffected by this slice, run to
confirm no accidental production touch); exact-gates quick for
multinomial-exact.R, OK on all seven arms; `lintr::lint_package()` clean;
`air format --check .` clean; `tools/check-doc-freshness.R` OK after
repointing two stale quoted-fragment cites in
docs/design/multinomial-mutation-arc.md to the respelled
test-multinomial-counts-mutation.R/test-calibration-midchain.R lines, and
correcting docs/design/threaded-predict.md's raw-`.Call` site count
(six to three, with the other two `retired:` - migrated onto `$predict`).

Slice S2, second part (same commit, 07297fa8): test-forest-basis-r5.R,
test-bcf-reporting.R, multinomial-equivalence.R, multinomial-exact.R and
composition-matrix.R migrated; sbc.R's BCF and multinomial arms are NOT -
see below. test-forest-basis-r5.R's own A5 site (`attr(control,
"bartcore.forests")$params` edited before `new()`) is KEPT as the plan's
Steps section anticipated: it pokes a raw param slot (a basis-carrying
forest's half-Cauchy SCALE, always 0 under every public forest() spelling,
since a basis forest's amplitude is structurally fixed-variance) that no
`forest()` argument can reach, so it stays exactly as written, already on
the class-API route (`new("dbartsSampler", spec$control, spec$model,
spec$data)`) rather than a handle. Its raw `.Call` re-checking
`$setForestBasis`'s own non-finite refusal is likewise unchanged - it is
already a defense-in-depth probe on a public sampler's pointer, not a
handle-creator leftover.

test-calibration-midchain.R's `bartcoreSetForestPriorScale` probe (flagged
in the first commit's report) is folded per the plan's rule: it was a
plain wrapper call, so S5 owns the wrapper's removal regardless of
reachability, and the wording it pins (the bridge's two-forest-vs-generic
"calibration map" split) has no public route - `$setCalibration` always
hits `refuseAmplitudeMutation`'s generic wording first on any
amplitude-carrying sampler. Both call sites now go through a raw pointer
`.Call(C_dbarts_bartcore_setCalibration, sampler$getPointer(), 0L, 1.5)`
directly, KEEP-ADDITIVE, with the wrapper gone from this file.

multinomial-equivalence.R and multinomial-exact.R's internal creator
calls folded onto `dbarts(x, factor(labels), family = "multinomial")` /
`dbarts(dbartsData(x, counts = ), family = "multinomial")` and the
`dbartsSampler` methods, one scenario/arm at a time, each verified against
its own baseline or exact target rather than by a separate A/B script
(the compare/exact-gate run IS the A/B proof, across every scenario at
once). multinomial-exact.R's arm 3 A5 site (`data@varTypes[1] <-
1L` marking a constant 0/1 predictor categorical) is respelled as a
`data.frame` with an actual `factor` column for both `x` and its test
matrix, verified to produce the same `varTypes`/`n.cuts` coding as the
old handle route before editing the arm; its `family = "logistic"` host
(arm 2) drops a redundant second internal creation entirely, using the
already-public `dbarts(..., family = "logistic")` sampler directly - the
same fold arm 2's OWN multinomial half needed for its throwaway host.
Every multinomial-exact.R arm intentionally SHIFTS draws (it is a
statistical, tolerance-gated harness, not bitwise), confirmed by a quick-mode
rerun landing well inside every arm's tolerance band.

composition-matrix.R: `multinomActiveRows` folded onto the same
`dbarts(d$x, factor(d$label), family = "multinomial", control = ctl(seed))`
spelling the file's neighboring `multinomBase` already used, then
`$setActiveRows`. This file fails at the base commit before either
function runs, on an unrelated `feature-matrix.md` table-header lookup
(`no unique table header for` `` `bart2()` ``); confirmed pre-existing on
`a37bb3cd` and left as is per instruction - not fixed, and the migrated
code verified separately, in isolation, since the file's own run never
reaches it.

sbc.R NOT migrated: budget (~400, 1.5x stop at 600) reached after the
five files above (roughly 350 changed lines). Its BCF and multinomial
arms are not a contained block - `.bcfNew`/`.bcfRun`/`.bcfGlue`/
`.bcfForest`/`.bcfSetResponse`/`.bcfStoreState`/`.bcfSetState` and the raw
`sampleTreesFromPrior`/`sampleNodeParametersFromPrior` `.Call`s recur
throughout `sbcFamilySpec`'s BCF branch and `sbcMakeMultinomial`, woven
into a simulation-based calibration harness spanning roughly a thousand
lines (~1114-2260). Investigation before stopping: every one of those
aliases DOES have a public equivalent reachable without refusal -
`dbarts(forests = )`, `$run`, `$getForestAmplitudes`, `$getForestFits`,
`$sampleTreesFromPrior`, `$sampleNodeParametersFromPrior`, and, the one
that looked doubtful, `$setResponse(y, updateScale = FALSE)`: BCF's
`refuseAmplitudeMutation` gates only on `isTRUE(updateScale)`
(R/bartcore.R bartcoreSamplerSetResponse), and every sbc.R call site
already passes `FALSE`, so the reused-sampler-across-replications pattern
`.bcfSetResponse` exists for is not actually blocked by the public route.
`sbcInstallBCFGlue`'s direct state-block write
(`state[[1L]][["glue"]][4:6] <- ...`) also has a public path:
`$storeState()` / `$state` / `$setState()`. So this is very likely a
straightforward, if long, mechanical fold - not a case needing A5's
"else KEEP" - but confirming that across every arm and re-running the
full SBC suite was more than this commit's remaining budget covers.
Left for a follow-on run.

Gates (this commit): full tinytest (shipped) 9207/9207 (unchanged from the
first commit - no test dropped or added); multinomial-equivalence.R
`--bitwise` on the reference build, 11/11 identical; bcf-equivalence.R
`--bitwise` on the reference build, 15/15 identical (unaffected by this
commit, re-run to confirm no accidental touch); multinomial-exact.R quick,
OK on all seven arms; `lintr::lint_package()` clean (benchmarks/ is not in
its scan); `air format --check .` clean; `tools/check-doc-freshness.R` OK,
no cite touched this commit.

sbc.R moved off the internal route 2026-09-27 (5b757f1e): its BCF and multinomial
arms (`sbcMakeBCF`, `sbcCheckBCFLatent`, `sbcBCFSample`, `runSbcBCF`,
`sbcInstallBCFGlue`, `sbcFamilySpec`'s BCF and multinomial branches,
`sbcMakeMultinomial`, `sbcCheckMultinomialProbs`) migrated off
`bartcoreBCFSampler`/`bartcoreMultinomialSampler` and the
inst/common/bartcoreHandle.R wrappers, onto
`dbarts(forests = list(forest(sd = , update.amplitude = ), forest(basis =
~ factor(z), sd = , amplitude.prior.variance = , update.amplitude = )))`
and `dbarts(x, factor(labels), family = "multinomial")`, plus the
`dbartsSampler` methods (`$run`, `$getForestAmplitudes`, `$getForestFits`,
`$setResponse`, `$sampleTreesFromPrior`, `$sampleNodeParametersFromPrior`,
`$storeState`/`$state`/`$setState`, `$getDispersion`). `sbcInternalFits`'
single-forest raw `.Call` folded onto `$getForestFits(1L)` the same way. The
file's own `source()` of inst/common/bartcoreHandle.R is gone - nothing
left in sbc.R calls a wrapper from it.

One raw `.Call` stays, in `sbcFamilySpec`'s Student-t branch:
`.Call(storeState, f$getPointer())[[1L]]$resid.df` reads the Student-t
residual df between samples. No public method mirrors `getDispersion()`
for it (no `C_dbarts_bartcore_getResidualDf` entry point), so it reaches
something no route above the bridge can.

A/B: `$getCalibration` came back bitwise identical to the old creator's
route on both BCF forests and all four multinomial categories at a small
(n = 40, K = 4) setting. The harness's own structural self-checks
(`sbcCheckBCFLatent`, `sbcCheckMultinomialProbs`) pass under the new code
with the same near-machine-epsilon residuals the old route left. A small
end-to-end `runSbcBCF`/`runSbcFamily` replication (R = 3) produces the same
shape and dimnamed functionals under both routes; the values themselves
differ, because the new single-creation route consumes one fewer
chain-seeding uniform per rebuild than the old host-then-wrap route did
(the RNG-shift trap the plan's Steps section names) - expected and
harmless here, since sbc.R is a Monte Carlo harness with no hardcoded
snapshot values. Every touched CLI arm (`bcf-weak`, `bcf-probit-weak`,
`bcf-logistic-weak`, `multinom`) ran end to end through the actual
`Rscript benchmarks/R/sbc.R` entry point at R = 2 with a shortened burn,
every embedded self-check and functional reporting PASS.

Gates: full tinytest (shipped) 9183/9183, 0 failed (this file is a
benchmark, not a tinytest, so the run is a no-touch check);
`lintr::lint_package()` clean; `air format --check .` clean;
`tools/check-doc-freshness.R` OK, unresolved-cite count unchanged (48) -
no doc cite touches this file's changed lines. ~217 changed lines (108
insertions, 109 deletions), well under budget.

Slice S3 LANDED 2026-09-27 (88be9298): the thirteen single-forest tinytest files,
inst/common/leafPriorChecks.R and the seven exact-gate benchmarks are off
`dbarts:::bartcoreSampler` and the inst/common/bartcoreHandle.R wrappers
(test-prior-init-composed-distribution.R keeps its source of that file for
`forestTrees()`; test-engine-constants.R had no handle site). No production R
or C++ change.

A5 sites, each A/B'd old route against new at matched seed placement:
- aft (test-aft.R, test-aft-heteroscedastic.R, test-active-rows-pins.R,
  aft-exact.R, aft-hetero-pit.R): `dbarts(x, cbind(exp(log.t), status),
  family = "aft")`. `log(exp(log.t))` differs from `log.t` in the last bit
  (45 of 200 rows in test-aft.R), so the A/B builds the old host on
  `log(exp(log.t))`: then draws, latents, sigma and the variance surface are
  bitwise identical. Checks that need the exact response read the sampler's
  own `data@y`; aft-exact.R's oracle reads the log of the times it passes.
  "Uncensored aft equals gaussian" is restated as a public aft sampler
  against a gaussian sampler on its `data@y`, each family asserted on the
  engine by its latents (aft's equal `data@y`, gaussian's are NULL).
- `model@node.scale <-` (aft-exact.R, t-exact.R, logistic-reference.R):
  `normal(k, scale = )`, which takes response units where the slot was
  internal, so the continuous gates pass `nodeScale * fitRange`; identical
  `$getCalibration` rows and bitwise draws.
- `family =` overrides: `dbarts(family = )`. test-bartcore.R's logistic host
  needs `normal(scale = 3)` (the probit default the handle inherited) to be
  bitwise; the cauchit and continuous-logistic refusals are pinned at
  `dbarts(family = )` by their R-side wording.
- `data@offset.test <- NULL` (logistic-reference.R, categorical-exact.R):
  `$setTestOffset(NULL)`, bitwise.
- `data@varTypes` flips and `n.cuts[1] <-` (test-bartcore.R's category, wide
  and setData hosts, categorical-exact.R, negbin-exact.R, ordinal-exact.R):
  `factor`/`ordered` columns and `dbartsControl(n.cuts = )`; same
  `varTypes`, `n.cuts`, calibration, and bitwise draws, dispersion and
  thresholds. The non-integer-code and over-cap refusals have no factor
  analog and use the matrix `varTypes` attribute dbartsData reads, reaching
  the same bridge wording.
Every exact gate passes in quick mode.

KEEP-ADDITIVE raw .Call, on a public sampler's or a PROD view's pointer:
test-aft.R's non-real status and test-bartcore-keepfits.R's non-logical
keepFits (type guards: the bridge would otherwise read the vector at the
wrong width); test-data-handle.R's six view-mutation refusals (a view keeps
no raw source to re-quantize from) and its view tree read (no method reads a
view); test-linear-leaves.R's view refusal; test-sampler-bridge-errors.R's
test-offset guard and test-sparse-factor.R's reference-level guard, which
were already raw and only lose the handle (S5's A3 pass owns both).

Dropped: test-active-rows-pins.R's handle arm of the all-ones pin (after the
fold it repeats the method arm above it) and its two raw value-scan pins,
plain and multinomial (the method refuses first, the C API has no setter,
not memory safety; the multinomial one is re-pinned on the method's
wording); test-aft.R's handle half of the creation-parity check (duplicates
the sampler half); test-data-handle.R's three view acceptance checks
(setResponse, setTestPredictor and predict on a view: paths no production
caller takes, not memory safety).

Traps beyond the plan's list: `updatePredictorPerObservationJointly()` takes
one shared column, not one per sampler; `$setForestWeights` on a multinomial
sampler refuses with its own wording before the bridge's. Restored by the
second reader: test-bartcore-keepfits.R's NA keepFits pin, on `$run` after a
`$setControl` with the slot edited, which passes dbartsControl's check.

Gates: full tinytest 9183/9183 (9183 at eef70acc: nine dropped above, nine
added, the four aft family assertions, three aft latent assertions, and
keepFits's two dbartsControl pins); exact-gates quick for aft-exact.R,
aft-hetero-pit.R, categorical-exact.R, logistic-reference.R, t-exact.R, negbin-exact.R and
ordinal-exact.R, all OK; lintr clean; air clean; check-doc-freshness OK. No
equivalence compare: equivalence.R sources none of the touched files.

Slice S4 LANDED 2026-09-27 (1b65b10f, baseline 0ffcd5b0, 19fd5dd4): `bart2Ordinal` and `bart2Negbin` run the
sampler's own engine; the second creation through `bartcoreSampler` and
its `$adoptPointer` are gone. Ordinal runs `sampler$run(n.burn, n.samples,
updateState = FALSE)`; the nbinom per-sample loop keeps `bartcoreRun` on
`list(ptr = sampler$getPointer())` for its summed GP warning. The two
multinomial fits call `sampler$run(..., updateState = FALSE)` and drop the
manual `warnOnGPFallback`. `bartcoreSampler`, `bartcorePredict`, the
inst/common alias and the RC method `adoptPointer` are deleted, with the
Rd sentences, the census entry (51 to 50 own methods) and the doc cites
(`retired:` in multinomial-mutation-arc.md, threaded-predict.md and this
plan's Context).

Reconciled with the predict na.action slice: `predict.bartOrdinal` and
`predict.bartNegbin` call `predictCodedTest(object$fit, rows$x, offset,
n.threads)`, the body of `$predict` that `predict.bart` and
`predict.bartMultinomial` already use, not `$predict` itself, which would
code the already-coded rows a second time. na.action, row names and the
no-surviving-row placeholder are untouched. For nbinom a scalar offset now
recycles, where the bridge refused it by length. The `$predict` path's
"lone NA means no offset" is unreachable from a fit: `subsetPredictInput`
refuses any NA in a predict-time offset or weights, a lone one included
(second reader's follow-up commit; before it, a lone NA gave `predict.bart`
NA rows, or on one row no offset). For nbinom the old route refused a lone
NA by length (n > 1) or gave NA rows (n = 1). Pinned in test-nbinom.R and
test-predict-na-action.R, and stated in bart.Rd's `offset` item and
na.keepPredictors.Rd.

Seeded proof, before and after, on the reference build against
origin/bartcore fb9364c7: seeded (`seed =`) ordinal fits at one and two
chains and two threads, and nbinom fits at one and two chains with train
and test offsets, are bitwise identical on every fit channel (train, test,
thresholds, dispersion, varcount), on `predict` (ev, bart, ppd, class, with
and without an offset), `extract(type = "ppd")`, `$getDispersion()`, a
continued `$run` and the stored state, with the same warnings. Multinomial
(labels and counts) is bitwise seeded and unseeded. Unseeded ordinal and
nbinom fits move, as expected.

Gates: full tinytest (shipped) 9187/9187 (9183 plus four nbinom offset
pins; no RNG-locked snapshot moved, so none was regenerated); the four
seeded-drift snapshot files on the reference build; tests/cpp;
check-rc-codoc (46 methods), lintr, air, check-win-drift,
check-doc-freshness, `pkgdown::check_pkgdown`. equivalence.R re-recorded
on the reference build as equivalence-1b65b10f.rds: against d49e2103, 51 of
53 scenarios identical, the movers exactly ordinal (max |z| 2.22) and
nbinom (2.59), z-mode passes; the new file reproduces 53/53 bitwise from a
second `--preclean` reference install. bcf-equivalence 15/15 and
multinomial-equivalence 11/11 bitwise. P17 oracle, FULL mode on the
shipped build: ordinal-exact.R gaps 0.0002 (tol 0.012) and 0.0002 (tol
0.040); negbin-exact.R gaps 0.0012 (tol 0.070), 0.0064 (tol 0.025) and
0.0027 (tol 0.070). MANIFEST row added, d49e2103 demoted, and the
baseline pins in cpp-tests.yaml, equivalence.yaml, mutation-battery.R and
feature-matrix.md moved. R CMD check --as-cran on a staged tarball built
with vignettes: Status 1 NOTE, the stale DESCRIPTION Date (pre-existing).

Slice S5 LANDED 2026-09-27 (f2b0f96d): deleted `bartcoreBCFSampler`,
`bartcoreMultinomialSampler`, `bartcoreMultinomialCountSampler`,
`bartcoreMultinomialDataSampler`, `validateCategoryTestOffset`, the bridge
entry `bartcore_createBCF` and its callee `createBCFHolder` (with the
registration and prototype; no .win mirror), and 28 of the 29 wrappers in
inst/common/bartcoreHandle.R, which now holds `forestTrees()` alone. No
caller remains in the tree, stan4bart, bartCause, bairrtt or treatSens.
dbarts.h and src/C_interface.cpp are unchanged.

Bridge messages: setCalibration's refusal is one message where it named the
softmax, two-forest or multi-forest map (R's `$setCalibration` refuses every
combiner-carrying sampler first); the three "requires a multinomial
(softmax) sampler" refusals share one helper, text unchanged. No C consumer
matches either.

A3, per raw `.Call` pin:
- dropped: setCalibration's two map-name pins (test-calibration-midchain.R);
  setTestOffset's "no off-sample basis" pin on a BCF sampler, whose guard
  `refuseUndefinedTestFits` is pinned through `$predict` and
  `$setTestPredictor` (test-bcf.R, test-bcf-mutation-pins.R).
- moved: the multinomial setSigma pin is now `$setSigma`, pinning its
  R-side refusal; the bridge guard stays pinned for probit and logistic
  (test-sampler-errors.R).
- kept, memory-safety or type backstops for callers that skip the R5 layer:
  multi-forest setData/setModel and setCounts negative/NA
  (test-multinomial-counts-mutation.R), setForestWeights and installForests
  (test-forest-weights.R, test-interactions.R,
  test-multiforest-warmstart-refusal.R), setWeights finiteness
  (test-sampler-errors.R), setTestOffset without test rows
  (test-sampler-bridge-errors.R), setResponse and run type checks
  (test-aft.R, test-bartcore-keepfits.R), setForestBasis non-finite
  (test-forest-basis-r5.R), setTestPredictor sparse reference
  (test-sparse-factor.R), create's sum-to-one tolerance.
- kept, additive: forest-index translation (test-forest-weights-r5.R),
  bridge acceptance of inputs no method passes (test-mutate-sparse-valued.R,
  test-predict-sparse.R, test-sparse-factor.R), the coded predict channel
  (test-predict-code-channel.R), view mutation (test-data-handle.R,
  test-linear-leaves.R).

Gates (second reader, with its fixup): `--preclean` installs of both
builds; full tinytest 9188/0; tests/cpp; on the reference build
equivalence.R 53/53, bcf-equivalence.R 15/15 and multinomial-equivalence.R
11/11 bitwise, no |z|; lint_package, air, check-rc-codoc, check-win-drift
and check-doc-freshness clean.

Slice S6 LANDED 2026-09-27 (f3fedd2a): `ResponseModel::varianceSurfaceForTesting`
and `ResponseModel::sigmaDegreesOfFreedomForTesting` left the base class;
the two on `GaussianResponse` and `AFTResponse` are plain members, reached
from Chain's two forwarders through `dynamic_cast`, null or 0 for every
other family. RTTI is on everywhere: neither Makevars.in, Makevars.win,
configure.ac, tests/cpp's Makefile nor any workflow passes `-fno-rtti`.
Deleted `Sampler::varianceTreeForTesting` (the fuzzer reads
`chain(c).varianceTree(j)`), `TResponse::estimatesResidualDfForTesting`
and `NBResponse::estimatesDispersionForTesting` (their tests now sweep a
fixed and a grid response and check nu or r held against moving), and
`Chain::setLevelGibbsForTesting` (testLevelGibbsAutomatic grows one
automatic sampler per arm and hands its state to a sampler created under
the arm's `SamplerOptions::levelGibbs`). Every `totalFits()` and
`totalFitsInForest` site holding a sampler reads `forestTotalFits`
through tests/cpp's `forestTotals`; the one bare-chain site,
`forestCacheGapRatio`, keeps `totalFitsInForest`, and `Chain::totalFits()`,
left with no caller, is deleted (dec-A52; second reader's fixup). dbarts.h
and src/C_interface.cpp are unchanged.

Gates: `--preclean` installs of both builds; tests/cpp `make clean &&
make`, plain and under ASan/UBSan, 305 ok, no diagnostic; full tinytest
9188/0; on the reference build equivalence.R 53/53, bcf-equivalence.R
15/15 and multinomial-equivalence.R 11/11 bitwise, no |z|; the four
seeded-drift snapshot files 27/0; lint_package, air, check-rc-codoc,
check-win-drift and check-doc-freshness clean; R CMD check --as-cran on
a staged tarball with vignettes: Status 1 NOTE, the stale DESCRIPTION
Date (pre-existing).

Engine test peer LANDED 2026-09-27 (c21a6211), the follow-on step
dec-A81 set after S6: the test hooks of Appendix A4 that S6 left in
place leave the production classes' public surface.
[`TestPeer`](../../src/bartcore/data.hpp) is forward-declared once in
the engine and defined only in
[test_peer.hpp](../../tests/cpp/test_peer.hpp); Chain,
AmplitudeForestCombiner, LinearGaussianLeaf, GaussianResponse,
OrdinalResponse, AFTResponse, NBDispersionPrior and NBResponse each
declare it a friend. A hook whose
body was a one-line read or a forward to a private kernel moved onto the
peer as a static function taking the object, and
the class lost it. The hooks with bodies of their own stay as private
members: [`Chain::forestTreeFits`](../../src/bartcore/chain.hpp),
[`Chain::accountStrandedLeafKStats`](../../src/bartcore/chain.hpp),
[`Chain::checkFusedSuffstatAgainstStock`](../../src/bartcore/chain.hpp)
and retired: [`LinearGaussianLeaf::statisticsCacheResidentBytes`](../../src/bartcore/model.hpp).
The ForTesting suffix is dropped throughout: a private member or a peer
function is test-only by construction. The two dynamic_cast forwarders
on Chain and AFT's forward to its contained Gaussian moved onto the peer,
since a private member of one class cannot forward to another's. A
second reader's fixup moved three more public reads with only test
callers: Chain's varianceFits and varianceTestFits
([`TestPeer::varianceFits`](../../tests/cpp/test_peer.hpp),
[`TestPeer::varianceTestFits`](../../tests/cpp/test_peer.hpp)) and the
bcfGlue reading on Chain and on AmplitudeForestCombiner
([`TestPeer::bcfGlue`](../../tests/cpp/test_peer.hpp)); production reads
the general amplitude channel
([`Chain::amplitudes`](../../src/bartcore/chain.hpp)).
[`Sampler::chain`](../../src/bartcore/sampler.hpp) stays public: it is
test navigation to a chain, not a read of hidden state.
ColumnStore declares no friend: its two test-storage reads were reads of
its public test block, which the tests now call directly, keeping
test_data.cpp off the engine stack the peer header pulls in. No hook had
a production caller; the tests/cpp build is the grep, as production code
can no longer name any of them.

Gates: `--preclean` install of the shipped build; tests/cpp `make clean
&& make`, plain and under ASan/UBSan, 305 ok, no diagnostic;
equivalence.R 53/53, bcf-equivalence.R 15/15 and
multinomial-equivalence.R 11/11 bitwise on the shipped build and, run
by the second reader, on the reference build (--enable-reference-build),
no |z|; the seeded-drift snapshot files 27/0 (second reader);
full tinytest 9198/0; lint_package, air, check-rc-codoc, check-win-drift
and check-doc-freshness clean.
