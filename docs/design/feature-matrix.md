# Response-model feature matrix

Status: living reference, updated in place whenever a cell changes.

The `retired:` cites below name constructs that are gone.

What each shipped response model can and cannot do, one row per model and one column per
capability that bears on scheduling; every SHIPPED and REFUSED cell carries a cite verified
against the live tree.

## Legend

| code | meaning |
|---|---|
| `S` | SHIPPED. Works today; the cite is the site that makes it work. |
| `R` | REFUSED on model or identification grounds - the refusal is part of the model, not a hole. The cite is the refusal site. |
| `M` | MISSING. Not built, no schedule. A cite, when given, is a guard that errors *because the thing is unbuilt* - a recorded open item, not a model refusal. |
| `-` | N/A. The concept does not apply to this row; the row footnote says why. |

No cell carries `P` (planned) or `?` (unverified), and `[fN by family]` flags a cell whose
code varies with the base family the row is built over. A code followed by a comma and words
qualifies the cell (`S, as probit` is shipped through the sampler the probit row names), and
`as probit` alone copies that row's cell. An `R` carries a mark, `[rN]`, for its reason under
[Reasons for the refusals](#reasons-for-the-refusals).

Cites are markdown links whose text is the symbol and whose target is the file, and they are
existence-checked by `tools/check-doc-freshness.R`; a cell's VALUE is adjudicated separately
from its cite.

## Rows

Twelve rows. Six are response models proper, reached through the engine's own `ResponseFamily`
enum ([`ResponseFamily`](../../src/bartcore/model.hpp): gaussian, probit, logistic, aft, ordinal, nbinom); the other six
are reached some other way, so they need rows rather than an enum read. Leaf models (constant,
monotone, linear) are an orthogonal axis, not rows; where one gates a capability the cell
or rule says so.

| key | model |
|---|---|
| gaussian | Gaussian (`ResponseFamily::gaussian`, [`GaussianResponse`](../../src/bartcore/model.hpp)) |
| student | Gaussian + Student-t residuals (`family = student()`, [`TResponse`](../../src/bartcore/model.hpp)) |
| probit | Binary probit ([`ProbitResponse`](../../src/bartcore/model.hpp)) |
| logistic | Binary logistic, weights = observation counts ([`LogisticResponse`](../../src/bartcore/model.hpp)) |
| ordinal | Ordered categorical, cumulative probit ([`OrdinalResponse`](../../src/bartcore/model.hpp)) |
| nbinom | Negative binomial, any positive shape, held or drawn ([`NBResponse`](../../src/bartcore/model.hpp)) |
| multinom | Multinomial softmax, K forests ([`MultinomialResponse`](../../src/bartcore/model.hpp) + combiner) |
| aft | AFT survival, log-normal ([`AFTResponse`](../../src/bartcore/model.hpp)) |
| hazard | Discrete-time hazard (person-period sugar, [`expandDiscreteTimeHazard`](../../R/dbarts.R)) |
| hurdle | Hurdle / two-part semicontinuous (R-side composition, [`bart2Hurdle`](../../R/bart.R)) |
| bcf | K-forest amplitude family, bcf's two forests being its K = 2 instance ([`AmplitudeForestCombiner`](../../src/bartcore/combiner.hpp)) |
| hetero | Heteroscedastic variance forest ([`buildVarianceForest`](../../src/bartcore/chain.hpp)) |

## 1. Structural signature

Five facts a bridge or engine predicate decides for every row, whichever R entry point reaches
it: a live case-weight channel ([`WeightsMeaning`](../../src/bartcore/model.hpp),
[`refuseBinaryWeightChange`](../../src/R_interface_bartcore.cpp)); a drawn rather than pinned sigma - pinned by a variance
forest owning the scale, or by the family's own definition ([`sigmaIsPinned`](../../src/bridge_core.cpp),
[`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp)); a persisted per-observation augmentation vector, a
`latents()` override ([`bartcore_getLatents`](../../src/R_interface_bartcore.cpp)); a non-trivial `fitScale`/`fitShift` at
creation, which makes `updateScale = TRUE` a re-anchor rather than a no-op ([f7]) - and, under a variance forest, one that
restates the scale leaf and its surface too ([`Chain::reanchorVarianceForest`](../../src/bartcore/chain.hpp)); and a
combined fit at test rows, which several forests have where each basis has values there
([`withTestBases`](../../R/forestBasis.R)).

| model | case weights | sigma | latents | unit-scale transform | test fits defined |
|---|---|---|---|---|---|
| gaussian | S [`GaussianResponse::setWeights`](../../src/bartcore/model.hpp) | S [`bartcore_setSigma`](../../src/R_interface_bartcore.cpp) | - [`bartcore_getLatents`](../../src/R_interface_bartcore.cpp) | S [`GaussianResponse::setOffset`](../../src/bartcore/model.hpp) | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| student | S [`TResponse::setWeights`](../../src/bartcore/model.hpp) | S [`bartcore_setSigma`](../../src/R_interface_bartcore.cpp) | S [`TResponse::latents`](../../src/bartcore/model.hpp) | S [`TResponse::setOffset`](../../src/bartcore/model.hpp) | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| probit | R [`isMaskedWeightFamily`](../../R/spec.R) [r3] | R [`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp) [r1] | S [`ProbitResponse::latents`](../../src/bartcore/model.hpp) | - [f7] | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| logistic | S [`LogisticResponse::setWeights`](../../src/bartcore/model.hpp) [f8] | R [`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp) [r1] | S [`LogisticResponse::latents`](../../src/bartcore/model.hpp) | - [f7] | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| ordinal | R [`isMaskedWeightFamily`](../../R/spec.R) [r3] | R [`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp) [r1] | S [`OrdinalResponse::latents`](../../src/bartcore/model.hpp) | - [f7] | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| nbinom | S [`NBResponse::setWeights`](../../src/bartcore/model.hpp) [f14] | R [`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp) [r1] | S [`NBResponse::latents`](../../src/bartcore/model.hpp) | - [f7] | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| multinom | S [`MultinomialForestCombiner::setWeights`](../../src/bartcore/combiner.hpp) [f14] | R [`refuseCountsMutation`](../../R/bartcore.R) [f9] [r1] | R ["reports nothing, by a DECIDED decline"](multinomial.md) [r4] | - [f7] | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| aft | M [`refuseBinaryWeightChange`](../../src/R_interface_bartcore.cpp) | S, no variance forest [`bartcore_setSigma`](../../src/R_interface_bartcore.cpp) / R, variance forest [`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp) [r2] | S [`AFTResponse::latents`](../../src/bartcore/model.hpp) | S [`AFTResponse::setOffset`](../../src/bartcore/model.hpp), a variance forest re-anchored with it [`Chain::reanchorVarianceForest`](../../src/bartcore/chain.hpp) | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |
| hazard | as probit [f5] | as probit | as probit | as probit | as probit |
| hurdle | - [f10] | - | - | - | - |
| bcf | S, gaussian/logistic [`bartcore_setWeights`](../../src/R_interface_bartcore.cpp) [f11] | S, gaussian only [`bartcore_setSigma`](../../src/R_interface_bartcore.cpp) [f11] | S, probit/logistic only [`Chain::latents`](../../src/bartcore/chain.hpp) [f11] | M [`refuseAmplitudeMutation`](../../R/bartcore.R) | S [`withTestBases`](../../R/forestBasis.R) [f15] |
| hetero | S, gaussian [`bartcore_setWeights`](../../src/R_interface_bartcore.cpp) / M, aft [`refuseBinaryWeightChange`](../../src/R_interface_bartcore.cpp) [f13] | R [`refusePinnedSigmaChange`](../../src/R_interface_bartcore.cpp) [r2] | -, gaussian [`bartcore_getLatents`](../../src/R_interface_bartcore.cpp) / S, aft [`AFTResponse::latents`](../../src/bartcore/model.hpp) [f13] | S [`Chain::reanchorVarianceForest`](../../src/bartcore/chain.hpp) | S [`bartcore_setTestPredictor`](../../src/R_interface_bartcore.cpp) |

Mutation channels and row subsetting read off the table: `setWeights`/`setSigma`/`getLatents`
follow their columns; `updateScale = TRUE`, on `setResponse`, `setOffset`, `setWeights` and
`setActiveRows`, follows the unit-scale column (a no-op where the transform is fixed, refused
where a re-anchor would break a coupling's or a variance forest's calibration); `setResponseRange`
is open on gaussian, student, aft and hetero, whose response has a range, and refused on the rest; test predictors, offsets and `predict()` follow the test-fits column;
`setResponse`/`setOffset`/`setPredictor` (+ per-observation) are open wherever a sampler
exists, except hurdle has none, and multinomial takes `setResponse` as its count matrix, or as a factor where
every row holds one trial, and never as a numeric vector, and blocks `setOffset` ([f9]). Three exceptions
follow from no column:

- A zero weight, which takes a row out of the likelihood and keeps it in the design, is taken by
  every sampler but an aft one: a precision of zero on gaussian, student and hetero, a count of
  zero on logistic, nbinom and multinomial, and one of the two values, 0 and 1, probit and
  ordinal take ([`enforceBinaryWeightPolicy`](../../src/R_interface_bartcore.cpp)).
- Whole-data `setData` (n free) is narrower than `setPredictor`: it is refused above one forest
  ([`refuseMultiForestMutation`](../../src/R_interface_bartcore.cpp)) but on multinomial, whose data carry the n x K count
  matrix ([`takeDataCounts`](../../R/bartcore.R)), and, since a replacement may change n, for aft too
  (["fix the censoring structure at creation"](../../src/R_interface_bartcore.cpp) on that conduit; the status itself moves
  through `$setResponse(y, status = )`).
- Hurdle's `-` cells are not "ask the two components": `bart()` takes its weights at 0 and 1
  only, a row in or out of both parts
  (["takes weights of 0 and 1 only"](../../R/bart.R)).

Two capabilities are universal, not columns: the mid-chain active-rows mask
([`Chain::setActiveRows`](../../src/bartcore/chain.hpp), every family except hurdle, multinomial's being GLOBAL,
[The contract](active-rows-mask.md#the-contract)) - which is also where a probit, ordinal or nbinom 0/1 weight
vector goes, at creation, on `setWeights` and on the whole-data conduit, on the first two in place
of the refusal their case-weights cell names
([`isMaskedWeightFamily`](../../R/spec.R)) - and `extract(type = "loglik")` (every row,
including hurdle's composed density and bcf's combined-fit score; multinomial's engine-side
channel stays undefined, see Gaps). A named leaf-prior sd, a number or a prior (`$getLeafPrior`/`$setLeafPrior`,
[Naming the leaf prior: k or sd](prior-defaults.md#naming-the-leaf-prior-k-or-sd)) is open on
every single-forest sampler, hetero included with its variance forest not counted
([`buildVarianceForest`](../../src/bartcore/chain.hpp)), and on several forests, where it is the
fitting function's leaf prior and reaches the forests that take it ([f11]); multinomial refuses it,
the softmax map setting its leaf scale ([`setLeafPriorOnForests`](../../R/fittingLevel.R)).

## 2. Reach

`xbart()` and the flat C API, cited by the token or by the refusal/absence. The flat column
reads DRIVABILITY rather than construction: each sampler named here is built in R, and the handle a
flat entry takes is the address in that object's external pointer.
[`dbarts_sampler_create`](../../inst/include/dbarts/dbarts.h) makes from C the one-forest ones with constant leaves, of every
family but multinomial.

| model | `xbart()` | flat C `dbarts.h` |
|---|---|---|
| gaussian | S [`xbart`](../../R/xbart.R), [`gaussian`](../../R/xbart.R) | S [`DBARTS_FAMILY_GAUSSIAN`](../../inst/include/dbarts/dbarts.h) |
| student | M [`xbart`](../../R/xbart.R) | S [`parseSamplerSpecification`](../../src/R_interface_bartcore.cpp), [`residualDf`](../../src/R_interface_bartcore.cpp) [f2] |
| probit | S [`xbart`](../../R/xbart.R), [`probit`](../../R/xbart.R) | S [`DBARTS_FAMILY_PROBIT`](../../inst/include/dbarts/dbarts.h) |
| logistic | S [`xbart`](../../R/xbart.R), [`logistic`](../../R/xbart.R) | S [`resolveFamily`](../../src/R_interface_bartcore.cpp), [`logistic`](../../src/R_interface_bartcore.cpp) |
| ordinal | M [`resolveClassificationFamily`](../../R/data.R) | S [`resolveFamily`](../../src/R_interface_bartcore.cpp), [`ordinal`](../../src/R_interface_bartcore.cpp) [f3] |
| nbinom | M [`xbart`](../../R/xbart.R) | S [`resolveFamily`](../../src/R_interface_bartcore.cpp), [`nbinom`](../../src/R_interface_bartcore.cpp) [f3] |
| multinom | M [`resolveClassificationFamily`](../../R/data.R) | S [`numFittedValuesPerObservation`](../../inst/include/dbarts/dbarts.h) [f4] |
| aft | M [`xbart`](../../R/xbart.R) | S [`DBARTS_FAMILY_AFT`](../../inst/include/dbarts/dbarts.h) |
| hazard | M [`xbart`](../../R/xbart.R) | S, as probit [f5] |
| hurdle | M | M [f10] |
| bcf | M [`xbart`](../../R/xbart.R) | S [`dbartsSpec`](../../R/spec.R), [`forests`](../../R/spec.R) |
| hetero | M [`xbart`](../../R/xbart.R) | S [`applyVarianceRecord`](../../src/R_interface_bartcore.cpp) [f3] |

Construction reach through `bart()`, `bartBT()` and `dbarts()` + R5: gaussian and probit reach all
three ([`bart`](../../R/bart.R), [`bartBT`](../../R/bart.R), [`dbarts`](../../R/dbarts.R)), `bartBT()` fitting a binary
response as probit; student, logistic and aft reach `bart()` and `dbarts()` only.
Ordinal, nbinom, multinomial, hurdle, hazard, bcf and hetero are out of `bartBT()`'s reach
entirely: it carries no `family` formal, so the by-name refusals it once held are gone
(retired: [`refuseBartOwnClassFamily`](../../R/bart.R), [`refuseBartRedirectedFamily`](../../R/bart.R)), and its
one response refusal is the categorical one at [f1]. `bart()` ships all six: ordinal ([`bart2Ordinal`](../../R/bart.R)), nbinom
([`bart2Negbin`](../../R/bart.R)), multinomial ([`bart2Multinomial`](../../R/bart.R)), hurdle ([f10]), hazard as
person-period sugar ([f5]), bcf and hetero through `forests =` / `variance =` ([f6]).
`dbarts()` + R5 ships every one but hurdle, which it refuses
(["two independent samplers"](../../R/dbarts.R)): ordinal and nbinom
([`dbarts`](../../R/dbarts.R), [`ordinal`](../../R/dbarts.R), [`dbarts`](../../R/dbarts.R), [`nbinom`](../../R/dbarts.R)), multinomial on the matrix
interface only ([f4]), and hazard, bcf and hetero by the same routes.

## 3. How a fit is built

[`dbartsSpec`](../../R/spec.R) resolves the seven single-forest tokens - auto, gaussian, probit,
logistic, aft, ordinal, nbinom - takes `family = "multinomial"` directly
([`dbartsSpec`](../../R/spec.R), [`multinomial`](../../R/spec.R)), reaches the K-forest amplitude family through
`forests =` ([`dbartsSpec`](../../R/spec.R), [`forests`](../../R/spec.R), each declared `forest(basis = ...)`) and a
variance forest through `variance =` ([`dbartsSpec`](../../R/spec.R), [`variance`](../../R/spec.R)); only hazard and hurdle
stay out of its reach. A `forests =` fit resolves gaussian, probit or logistic only, aft,
ordinal and nbinom being refused by name at the R layer, the bridge and the factory alike
(["a model of several forests does not support family"](../../R/spec.R),
[`refusedAmplitudeKindReason`](../../src/sampler_build.cpp), [`createAmplitudeSampler`](../../src/bartcore/factory.hpp)); `bart()` reaches the
same machinery through a `forest()` formula term, under an identical gate ([f6]).

## 4. Composition rules

A variance forest requires `family = "gaussian"` or `"aft"`
(["a variance forest requires family"](../../R/spec.R), [`compositionIsRefused`](../../src/bartcore/factory.hpp)) -
heteroscedastic IS that capability, so its row carries no variance-forest cell. The other four
single-forest families - probit, logistic, ordinal, nbinom - are refused because each already
routes precision through its own latent channel, the one a variance forest divides into; aft
has no such channel, so under aft each censored latent is instead redrawn at its own s(x_i)
([`AFTResponse::refreshLatents`](../../src/bartcore/model.hpp)). Even under either family it refuses Student-t residuals
(["does not support Student-t residuals"](../../R/spec.R),
[15. Post-landing: Student-t residuals refused (2026-08-17)](heteroscedastic.md#15-post-landing-student-t-residuals-refused-2026-08-17)) and monotone constraints
(["not supported with monotone constraints"](../../R/spec.R)). It never takes DART either
([`buildVarianceForest`](../../src/bartcore/chain.hpp) leaves `useDart` at its default false).

DART is refused for both multi-forest couplings by value, with a split-probability vector that
is not uniform - bcf at ["a model of several forests does not support 'split.probs'"](../../R/spec.R),
multinomial at ["'split.probs' (a vector that is not uniform, or dart())"](../../R/spec.R) -
and each coupling's forest builder hard-sets `forest.useDart = false` whatever the route asked
for ([`buildSpecifiedForest`](../../src/bartcore/chain.hpp), [`buildMultinomialForest`](../../src/bartcore/chain.hpp)). A donor warm start
is refused, as `M` rather than `R`, wherever the sampler carries several forests: bcf and the
multinomial `bart` arc, which refuses before it builds its K forests ([f12]); every other
family's `bart` arc takes `warm.start`, and grow-from-root ships on every family, covered at two
forests, and is gated by the LEAF model rather than the family - linear leaves are
refused in [`growFromRoot`](../../R/dbarts.R) and a no-op in [`growForestFromRoot`](../../src/bartcore/chain.hpp), so every family
reads "constant leaf".

## 5. Combiners and couplings

Two rows sit on a COMBINER, an object holding K forests plus the rule that combines their fits
into one location per observation ([`ForestCombiner`](../../src/bartcore/combiner.hpp),
[The ForestCombiner<L> hierarchy](forest-combiner.md#the-forestcombinerl-hierarchy)): multinomial's is a softmax over K
category forests, bcf's the AMPLITUDE family, forest f's fit at row i scaled by
`dot(a_f, B_f(i, .))` ([The amplitude layout](multiplier-combiner.md#the-amplitude-layout)). A
K-forest chain takes its response model from `AmplitudeSpec::family`
([`AmplitudeSpec::family`](../../src/bartcore/combiner.hpp)) at the `switch (facts_->kind)` arm of its constructor
([`Chain`](../../src/bartcore/chain.hpp)), which makes the bcf row family-dependent ([f11]).

## 6. Storage, rows, forest options and latent draws

What the engine's builders take beyond the family. Each rule has its probes in
[composition-matrix.R](../../benchmarks/R/composition-matrix.R), on some of the families it names and
not on all; a refusal below is `M`, a thing not built, but the last rule's, which is `R`.

- **Single precision.** `storage = "single"` is taken by a gaussian or Student-t fit with constant
  leaves, weighted or not, over dense or sparse predictors, and by a gaussian `xbart()`. It is
  refused for the latent families and aft, for monotone and linear leaves
  (["currently supported only for gaussian models"](../../src/sampler_build.cpp)), under a
  variance forest, for several forests
  ([`refuseForestComposition`](../../src/sampler_build.cpp)) and multinomial
  ([`refuseMultinomialStatement`](../../R/spec.R)).
- **Sparse predictors.** A `dgCMatrix` is taken at creation by every family but hurdle, the survival
  ones, hetero, several forests and multinomial included, by its test rows where it takes any, by
  `$setData` wherever a dense one is, whatever the sampler held, and by `xbart()`; hurdle
  (["does not take a sparse design matrix"](../../R/bart.R)) refuses it.
- **`subset`** keeps the rows it names on every family, multinomial included; on a hazard fit it
  names subjects.
- **Per-column `n.cuts`** are taken by every sampler, one of several forests included: every forest
  splits on the one set of cut points each column has ([`ColumnStore::build`](../../src/bartcore/data.hpp)).
- **Test rows** given at creation follow the test-fits column: several forests take them where every
  basis is written as code, at `dbarts()` and `bart()` alike, and
  `extract(type = "forest", sample = "test")` returns each forest's fits there; a basis given as
  values is refused with them ([f15]).
  Every family that takes test rows, or new rows at `predict()`, takes them as
  [`at()`](../../R/at.R) too ([at.md](at.md)).
  Where they are taken, a run's last test fits are what `$predict` returns at those rows from the
  current trees, for constant and linear leaves. A hetero sampler's `$predict` returns the
  variances beside the means, from its kept trees and from the current ones alike
  ([`predictFromSource`](../../src/R_interface_bartcore.cpp)).
- **Forest options.** `vars`, `n.trees`, `power` and `base`, `blocks` and `interactions` written in
  `forest()` shape the trees of the forest they are written on, on a sampler of one forest, of
  several, and on every category's forest of a multinomial one; `sd` and `amplitude` do on several
  forests ([`buildSpecifiedForest`](../../src/bartcore/chain.hpp),
  [`buildMultinomialForest`](../../src/bartcore/chain.hpp)).
- **Latent draws.** Logistic weights may be fractional; nbinom's and multinomial's must be whole.
  `$getLatentStepCounts` reports on logistic samplers, bcf's logistic sub-case included, and on
  nbinom and multinomial ones, and is `NULL` on every other; a multinomial row never steps, so its
  steps are 0. `freshLatentsAfterChange = FALSE` lets a logistic or nbinom sampler's unchanged rows
  of large count step again after a change between sweeps, where the default draws every row afresh
  ([`setFreshLatentsAfterChange`](../../src/bartcore/sampler.hpp)).
- **Rows of large totals.** A row whose latent would be Polya-Gamma of shape 100 or more takes gamma
  latents in its place ([`GammaRowSet`](../../src/bartcore/gammarows.hpp)) on logistic and nbinom
  samplers, on bcf's logistic sub-case and on multinomial ones: the draws of each forest's trees, and
  of each forest's coefficients, are then kept or refused as a whole. A row that a forest gives a
  weight of its own other than 0 or 1 (`$setForestWeights`) keeps its Polya-Gamma latent.

## Evidence

The per-model equivalence baseline, SBC verdict and tinytest inventory are
[9. Per-model evidence](../plans/review-2026-08-24/gate-ledger.md#9-per-model-evidence). Three canonical baselines:
`equivalence-dee52d28.rds` (61 scenarios), `bcf-equivalence-e72ce60b.rds` (19 scenarios) and
`multinomial-equivalence-e72ce60b.rds` (12 scenarios), all in benchmarks/baselines/MANIFEST.

## Gaps

Candidate work items grouped by what would need to change, not by which model asks; scheduling
is VD's. REFUSED (`R`) cells are absent, being part of the models.

| work item | unblocks | pointer |
|---|---|---|
| `xbart()` family coverage ([`xbart`](../../R/xbart.R) admits only auto/gaussian/probit/logistic) | student, ordinal, nbinom, multinom, aft, hazard, hurdle, bcf, hetero | the ordinal and multinomial refusals name `bart()` |
| Multi-forest donor warm start | bcf, multinomial | [`refuseMultiForestWarmStart`](../../src/R_interface_bartcore.cpp), [f12] |
| SBC gamma3 re-run at full chain length | ordinal | docs/plans/sbc-family-tiers.md |
| An engine per-observation log-likelihood channel | multinomial | [`multinomialLogLik`](../../R/generics.R) |
| Whole-data `setData` | bcf | docs/design/model-space-survey.md, Doors 1 and 3 |
| Each forest's size restated on a new response scale, for `updateScale = TRUE` | bcf | dec-B362; the board's multiforest-scale-rederive |
| Case weights: a censored row's latent under one | aft, and hetero over it | dec-B563, ["deferred rather than half-specified"](survival.md) |
| Test rows beside a basis given as values | bcf | [f15] |
| Active-rows-mask evidence for the latent sub-families | bcf | docs/plans/bcf-latent-evidence.md; the exact gate is recorded, SBC is measured (both latent arms a chain-length finding rather than a matrix member) and the three equivalence scenarios are in the baseline, so the mask is what is left |

**Not gaps** - structurally impossible or settled by decision, not open work:

- Hazard's and hurdle's absence from `xbart()`, and hurdle's from the flat C API: neither owns
  engine code to expose ([f5], [f10]).
- Their absence from the SBC matrix: both designs break exchangeability on `y0` and neither
  owns sampling code (docs/plans/sbc-family-tiers.md).
- BCF's missing `bcf()`/`bartBCF` verb: it ships in bartCause, the K-forest capability itself
  being reachable ([Public creation surface (2026-08-10 to 2026-08-11)](bcf.md#public-creation-surface-2026-08-10-to-2026-08-11), [f6]).
- Multinomial's per-forest active-rows mask: refused permanently on softmax log-sum-exp
  grounds, not unbuilt ([Per family](active-rows-mask.md#per-family)).
- Multinomial's `$getLatents()`: a decided decline - the augmentation is meaningless between
  sweeps (["reports nothing, by a DECIDED decline"](multinomial.md)).
- aft's missing MANIFEST row for `benchmarks/R/aft-exact.R`: not a gap. The exact-gate scripts
  (aft-exact.R and its siblings run from `.github/workflows/exact-gates.yaml`) compare the
  engine's draws to an analytic or brute-force-enumerated target computed in-script, reading no
  recorded baseline file, so none of them - not just aft's - carries a MANIFEST row; the file
  documents only the `.rds`/`.csv` baselines under benchmarks/baselines/.

## Reasons for the refusals

One for each mark on an `R` cell of the two tables: the constraint, or the ruling. A cell that shares
a reason shares its mark. [composition-matrix.R](../../benchmarks/R/composition-matrix.R) stops on an
`R` without one.

[r1] The model has no residual scale to set: a binary, ordered or categorical outcome's spread is fixed by its
link, a count's by its mean and shape.

[r2] The variance forest draws each row's residual scale, so there is no one sigma to set.

[r3] A weight of w stands for w identical rows, which puts a row's normal probability to the power w, and that
power has no latent of one draw. For a whole w each copy could draw its own latent; dec-B563 leaves that out.
There is no residual scale for a weight read as a precision to multiply. The weights 0 and 1, a row out or in, are
taken (ruled, dec-B563 and dec-B564).

[r4] A category's latent is drawn against the other categories' fits, which move within the same sweep, so read
between sweeps it is conditional on fits no longer there. Every use of it is reached through the fits and the
category offset (ruled: ["reports nothing, by a DECIDED decline"](multinomial.md)).

## Footnotes

[f1] `bartBT()` carries 0.9-34's argument list and no `family` formal at all
([`bartBT`](../../R/bart.R)), so the by-name family refusals and the token tables behind them are
gone (retired: [`bartRedirectedFamilies`](../../R/bart.R), [`bartOwnClassFamilies`](../../R/bart.R)); its one
response refusal is a factor of three or more levels, whose message names both remedies
([`refuseLegacyFactorResponse`](../../R/bart.R)). `family = student()` is the separate Student-t
lever, at the modern door alone. `"twopart"` is not a family token at either door: it is refused
the same way any other unrecognized token is
([`resolveFamily`](../../R/family.R)).

[f2] Student-t is no `family` token at R's doors and not in the family admission list
[`parseSamplerSpecification`](../../src/R_interface_bartcore.cpp) reads: a finite `resid.df` on the model SEXP selects it
([`parseSamplerSpecification`](../../src/R_interface_bartcore.cpp), [`residualDf`](../../src/R_interface_bartcore.cpp),
gaussian-only, refused elsewhere by ["student residuals require a continuous"](../../R/spec.R)), and the engine family stays
`gaussian`. A `dbarts_sampler_spec` names it as [`DBARTS_FAMILY_STUDENT`](../../inst/include/dbarts/dbarts.h).

[f3] Ordinal and nbinom each ship a `DBARTS_FAMILY_*` enumerator, and a `dbarts_sampler_spec` states their categories and
shape. Heteroscedastic has neither an enumerator nor a field there: R states it on the model
([`parseModel`](../../src/R_interface_bartcore.cpp), [`applyVarianceRecord`](../../src/R_interface_bartcore.cpp)), and the flat
API drives the sampler so built.

[f4] `dbarts(x, y, family = "multinomial")` (matrix interface only) takes a counts matrix or a
one-hot-expanded factor response ([`dbarts`](../../R/dbarts.R), [`multinomial`](../../R/dbarts.R),
[`resolveMultinomialCounts`](../../R/data.R)); there is no separate creation entry, and
`dbarts_sampler_create` refuses the family. A multinomial sampler built in R runs and predicts through the flat API: its train,
test and predict buffers are K fitted values per observation wide
([`numFittedValuesPerObservation`](../../inst/include/dbarts/dbarts.h)), its split
counts one set per category forest ([`numVariableCountForests`](../../inst/include/dbarts/dbarts.h)),
and a flat predict takes its offset as a rows x K matrix, as R's does. The counts and the
category offsets stay R methods: `dbarts_sampler_setOffset` and
[`dbarts_sampler_setTestOffset`](../../src/C_interface.cpp), which take one value a row, refuse the
sampler, and the second refuses every sampler of several forests.

[f5] The three `"hazard"` spellings are person-period ingestion sugar:
[`expandDiscreteTimeHazard`](../../R/dbarts.R) expands the design and remaps the token -
`"hazard"`/`"hazard.probit"` to `"probit"`, `"hazard.logistic"` to `"logistic"` - before any
model is built, adding no engine code. The row is therefore the probit row (case weights `R`,
latents the truncated-normal draws) or, under the third spelling, the logistic row (case weights
`S` as positive-integer counts, latents the Polya-Gamma omegas). The expansion stays on the R side,
so the flat API drives the probit or logistic sampler that results and has no hazard entry
([Discrete-time hazard (LANDED 2026-07-18, 4bcdccf)](survival.md#discrete-time-hazard-landed-2026-07-18-4bcdccf)).

[f6] `treatment` is not a `bart()` formal; the K-forest amplitude capability comes from a
`forest()` formula term, rewritten into the same `forests =` channel `dbarts()`/`dbartsSpec()`
use ([`ingestFormulaTerms`](../../R/formulaTerms.R)).

[f7] `updateScale` re-derives the internal response transform. The latent families have
`fitScale() == 1` and `fitShift() == 0` by definition and multinomial has no transform, so there is
nothing to re-anchor and a stated TRUE is taken and ignored at every setter that has the argument (`setResponse`,
`setOffset`, `setWeights`, `setActiveRows`, `setData`). Multinomial's `setOffset` is refused with the
flag or without it ([f9]), and a sampler of several forests refuses the flag under every family. A count
fit's center is a shift, and is re-derived though its cell reads "-"; on `setWeights` and
`setActiveRows` it is read from the rows the call leaves in.

[f8] Logistic weights are the counts its Polya-Gamma latents are built from, so a swap is a
model change: after [`LogisticResponse::setWeights`](../../src/bartcore/model.hpp) the next sweep draws omega against
the new counts. Every conduit takes what creation does: any finite count from 0 up, fractional ones included
([`enforceBinaryWeightPolicy`](../../src/R_interface_bartcore.cpp)).

[f9] Multinomial carries a counts response: the shared counts guard, keyed on `samplerCarriesCounts`, blocks every
mutation conduit that would touch the response ([`refuseCountsMutation`](../../R/bartcore.R); full
inventory [1. Problem statement and inventory](multinomial-mutation-arc.md#1-problem-statement-and-inventory)), except
`setResponse`, which takes the response as its formula writes it, the n x K count matrix
([`bartcoreSamplerSetCounts`](../../R/bartcore.R); dec-B628) or, where every row holds one trial, a factor
([`factorAsCounts`](../../R/bartcore.R); dec-B656), and refuses a numeric vector, `setData`, whose data carry that matrix
([`takeDataCounts`](../../R/bartcore.R); dec-B640), and `setWeights`, which takes whole counts ([f14]). A binomial sampler, a logistic one whose data carry
counts of successes and failures, takes `setResponse` as the n x 2 matrix or a vector of successes, and `setData`
([`bartcoreSamplerSetBinomialResponse`](../../R/bartcore.R)).

[f10] Hurdle has no sampler of its own: [`bart2Hurdle`](../../R/bart.R) composes two ordinary `bart()`
fits - zero-part probit and lognormal positive part - glued at report time
([2. Decision (fork 1, the gating question) - COMPOSE IN R, do not build in the engine](hurdle.md#2-decision-fork-1-the-gating-question---compose-in-r-do-not-build-in-the-engine)).

[f11] Under a latent sub-family the amplitude combination is the index on the link's fixed
scale, so sigma is pinned and the transform the identity
([The model](multiplier-combiner.md#the-model)), while [`Chain::latents`](../../src/bartcore/chain.hpp) bare-delegates
to the sub-family's own model with no coupling gate. A named leaf-prior sd is taken at creation and by
`$setLeafPrior` alike: it is written on the one forest with no basis, or shared out as the total of those that have
none (dec-B515, dec-B540; [`setLeafPriorOnForests`](../../R/fittingLevel.R)), the engine resolving each forest's
statement in [`forestMapEntry`](../../src/bartcore/combiner.hpp). [`Chain::setForestNamedSd`](../../src/bartcore/chain.hpp),
the one-forest writer, still returns false whenever a combiner is installed.

[f12] A multi-forest DONOR warm start is refused at the forest count everywhere
([`refuseMultiForestWarmStart`](../../src/R_interface_bartcore.cpp)), the multinomial `bart` arc
reading the count from its response ([`refuseWarmStartAtForests`](../../R/bartcore.R)): the
install takes a saved slot's trees but the donor's LIVE amplitudes, and nothing tests the result above one forest
([The mutation-legality table](bart-as-a-component.md#the-mutation-legality-table),
[Mutation surface](bcf.md#mutation-surface)).

[f13] A variance forest is built over gaussian or aft ([`compositionIsRefused`](../../src/bartcore/factory.hpp)); its
row's channels otherwise follow the base family's own row, except sigma and `updateScale`,
which the variance forest pins or refuses for both regardless of family. `setData` stays
refused under aft as always, since a whole-data replacement may change n
(["fix the censoring structure at creation"](../../src/R_interface_bartcore.cpp) on that conduit); the status itself moves
through `$setResponse(y, status = )`.

[f14] Nbinom and multinomial weights are counts, a row of count w drawn as its w copies and a count of 0 a row out
([frequency-weights.md](../plans/frequency-weights.md)); any other value than a whole number is refused.

[f15] A sampler of several forests sums them at new rows by `$predict`, from its saved or its current trees
([`predictForestsSum`](../../R/dbarts.R)), as `predict` of a `bart()` fit does, and at its test rows in the engine
([`linkTestRows`](../../R/atTest.R)), with the bases that R works out there from the code in force
([`withTestBases`](../../R/forestBasis.R)). A basis given as values has none at test rows but
those that `$setTestPredictor(bases = )` or `$setForestBasis(basis.test = )` give; without them the call stops, as
`test =` does ([`refuseBasisOfValues`](../../R/forestBasis.R)). A fit keeps the combined fits and each forest's
([`extractForest`](../../R/generics.R)), dec-B988.

