# Linear leaves

Status: LANDED, 2026-07-04 (all four stages, and xbart/view support as stage 5).

Wave-2 model, phase 5 of core-generalization.md. The first leaf model
beyond the constant leaf: each bottom node holds a small Bayesian linear
regression, so a forest fits smoothly-varying coefficients
(Chipman-George-McCulloch treed regression; the varying-slope structure
of Bayesian Causal Forests when the leaf covariate is a treatment
indicator).

ALL FOUR STAGES LANDED 2026-07-04, and the one deliberate deferral -
xbart/view support - landed the same day (stage 5 below). The four open
decisions at the end of this doc were implemented per their
recommendations (explicit column designation, slope sd = intercept sd,
chi-k over all coordinates, beta.<name> reporting) - any can be revisited
before release.

## Model

A designated, small set of q predictor columns u(x) enters every leaf:
leaf fit = b0 + b'u(x), with conjugate normal priors on (b0, b), so the
marginal over the parameters stays closed-form and the existing
conjugate MH moves apply unchanged. The constant leaf is the q = 0
special case and keeps its own code path untouched.

- Leaf covariates are threshold-splitting columns only - numeric or
  ordered factor; a categorical column in the set is an error (its codes
  are unordered - interact via splits instead). Leaf models consume raw
  column values, never codes.
- Internally the leaf covariates are standardized (training mean and sd,
  stored on the store) so the prior is expressed on a comparable scale;
  reported parameters stay on the internal standardized scale like leaf
  values today.
- Priors: b0 ~ N(0, (scale / k)^2) exactly as the constant leaf;
  b_j ~ N(0, (scale / k)^2) on the standardized covariates. scale is
  node.scale / sqrt(numTrees) as today. No cross-coordinate prior
  correlation; the posterior is the usual ridge normal with
  V = (U'WU / sigma^2 + P)^-1. With M = U'WU + ridge I, ridge =
  (k / scale)^2 sigma^2, the leaf factors M by Cholesky of a (q+1) x (q+1)
  block where theta = ridge / max_a M_aa is at least theta* = 25 eps /
  1e-9 = 5.55e-6 (LinearGaussianLeaf::choleskyIsAccurate). Below it the
  rounding of U'WU is no longer small against the ridge: on a leaf whose
  covariates have no spread, Cholesky's pivots go negative near theta =
  1e-16, and from k / scale near 1e-8 such leaves scored NaN. There the
  leaf takes the square-root factor of the stacked system
  [W^1/2 U, W^1/2 z; rho0 I, 0], rho0 = (k / scale) sigma, by Householder
  reflections (ridgeRegressionFactor; Gill, Golub, Murray and Saunders
  1974, eq. (6) and section 5.2), whose diagonal is at least rho0 and whose
  quadratic form is at most z'Wz at any k. The bound on theta* is
  measured: Cholesky's score erred by at most 8.2 eps / theta over 92 tied
  and generic leaves, so by about 3e-10 at theta*, and no leaf of twelve
  ordinary gaussian and logistic fits came within twenty times of it
  (smallest theta 1.3e-4). Above theta* every value is as before, bit for
  bit.
  The factor is not exact on every leaf. On a leaf whose rows do not span
  its coefficients (tied covariate values, a duplicated column, fewer rows
  than coefficients), its answer degrades once k / scale falls below about
  1e-14: the score errs by 2 to 7 nats at 1e-16 and by up to 2616 at 1e-300,
  and the fitted values at the leaf's own rows by 0.25 posterior sd at
  1e-16 and 3e3 at 1e-20. R's own QR (LINPACK and LAPACK Householder) errs
  as much on the same inputs. No measured route does better. Leaves whose
  rows span their coefficients are exact to rounding at every k.
  Such a fit stops (dec-B949). A draw below theta* reads the factor's
  diagonal: R_jj / sqrt(M_jj) is the sine of the angle between column j
  of the stacked system and the span of the columns before it, so where
  it is below c eps, c = 256, the rows set that direction no better than
  rounding and the prior is weaker still
  (LinearGaussianLeaf::isSetByRounding). The draw is taken as before and
  marks the leaf; the chain's sweep check, which reads the mark ahead of
  the values it checks, throws NonFiniteSweep with the quantity "linear
  leaves" and the cause "k is too small for the linear leaves to be
  computed accurately", the fit's k and the sweep check's class, fields
  and call. A column without spread on the leaf (its R_jj is rho0 =
  sqrt(M_jj)) never marks it, and the score never does: a score's error
  costs at most a proposal's acceptance, a draw's error enters the fit.
  The constant is measured against an 800-digit reference over 7252 draws
  (k / scale 1e-8 to 1e-300, q 1 to 4, sigma^2 1 and 0.04; one row, tied
  rows, fewer rows than coefficients, collinear and duplicated columns,
  near-collinear columns at 1e-3 to 1e-14, a zero column, and leaves the
  rows determine). A draw's error is about K eps / ratio with K from 0.26
  to 5.9 (5th to 95th percentile, at most 15) and its score's about the
  square of that. Every draw erring by 0.25 posterior sd or 0.25 nats had
  a ratio below 66 eps, and every one within 1e-4 a ratio above 1660 eps;
  c = 256 lies between, and none of the draws left running erred by more
  than 0.031 sd or 0.051 nats. Leaves whose rows determine them with
  columns well apart have ratios above 1e13 eps and run at any k; nearly
  collinear columns are determined by their rows and can still stop.
  Tighter pairs of tolerances overlap: an error of 0.1 sd and one of 0.01
  sd share ratios between 14 and 80 eps.
  So not every fit at k from 1e-10 to about 1e-20 runs (dec-B955).
  bart() starts from trees drawn from the prior, which hold one-row
  leaves, so its fits stop at sweep 1 at a fixed k of about 1e-14 or
  below; one under a k prior whose scale is that small stops at sweep 2,
  and a logistic fit at an offset near 1e14, which draws k down with it,
  stops when a leaf of tied rows is drawn. A sampler started from
  single-leaf trees runs wherever its leaves are right, at k = 1e-20
  included.

Stage-4 (R surface) notes:

- node.prior = linear(columns, k) on dbarts(): a dbartsLinearPrior
  whose raw designation (names or indices) resolves against the model
  matrix in parsePriors (resolveLeafCovariates: exact column names or
  1-based indices, duplicates and categorical columns rejected via
  data@varTypes - an ordered factor is eligible, its codes being ordered -
  any number of columns, dec-B366). An unresolved designation cannot enter
  dbartsModel directly, mirroring the split.probs guard. bart2
  constructs node.prior = normal(k) internally and does not reach
  linear; xbart had no node.prior and the data-handle creation path
  refused designations outright (both lifted by stage 5).
- The bridge dispatches through bartcore::createSampler (both
  instantiations now ship; speed compare stayed at-or-below baseline,
  .so 442 -> 529KB total including the format code). parseModel reads
  the resolved columns off the prior; setModel refuses a designation
  change (the leaf model is a template instantiation, fixed at
  creation).
- State objects gain tree.params/saved.params slots (REALSXP, each
  tree's slopes concatenated, pre-order by leaf; split by the (m+1)/2
  leaf counts of tree.sizes). Linear-leaf states require them.
- getTrees emits one slope column per covariate (NA on internal
  nodes), generically named C-side and renamed beta.<column name> by
  the R wrapper (open decision 4, implemented as recommended);
  plotTree labels linear leaves "b0 + b1 name ...". printTrees prints
  "b:" slope lists at leaves.
- Gates: tinytest test-linear-leaves.R (17 asserts: designation
  validation, slope recovery, saved-tree replay vs recorded test
  fits, beta columns, bitwise state round trip through the R slots,
  fixed-designation refusal, forced predictor mutation, probit
  smoke); full suite 2209/60; equivalence identical draws; speed
  clean; R CMD check --as-cran.

Stage-5 (views/xbart) notes:

- ColumnStore::buildFromParent takes the designated columns and gathers
  their raw values by row (training and test), so views serve leaf models
  while staying self-contained. The leaf over a view derives its
  standardization from the view's own rows, as a fit on them would (a
  full-rows view is bitwise identical to the raw-data path; component
  test); until response-scale-rows slice D the constants came from the
  parent's full data, so every fold ran the prior a full-data fit would.
  One helper, standardizationMomentsForColumn (data.hpp), defines the
  moments: the corrected mean of values scaled by a power of two and the
  sum of squares taken about it, over the rows one rule reads (LeafRows),
  with a reading of spread, one value, no value or rounding. Values and
  constants that do not standardize to a finite number on every row are
  refused at every install (standardizationBreak, data.hpp).
- The leaf model reads raw values through ColumnStore::rawColumn /
  rawTestColumn, however a column is stored (data-store.md, "Codes vs
  raw"), and takes supplied constants via
  suppliedStandardization. Non-view paths compile the same arithmetic
  (gates: equivalence identical draws, suite green).
- createSamplerOverStore dispatches on the designation exactly as
  createSampler, plus requires the store to serve raw values for every
  designated column, which a view built without the gather does not. The
  bridge's refusal is gone; views still refuse the raw-x mutation surface
  (setPredictor and friends, setData, setCutPoints, setState).
- xbart gained node.prior (default NULL = normal(k), today's behavior):
  linear(columns, k) resolves its columns against the model matrix
  (factor columns rejected), a k inside the supplied prior stands in for
  a missing k argument, and the k grid argument overrides per cell as
  always (cells always run fixed k).

Stage-3 deltas:

- Each live tree persists its parameter blocks (Chain::paramsByTree_,
  arena-indexed, stride numParams) - the source of truth for flatten,
  state, prediction, and the mutation flows, replacing recovery from
  fits. Draws land there directly; sampleTreesFromPrior zeroes them.
- FlatNode stays {variable, value, flags} with the intercept in value;
  slopes ride side arrays, numParams - 1 doubles per leaf in pre-order:
  Tree::flatten/buildFromFlat/collapseEmptyNodes/mapOldCutPointsOntoNew
  and the print helpers take a defaulted paramStride (and slope array),
  so every scalar call site compiles the identical arithmetic (verified:
  equivalence identical draws). ChainStateData gains treeParams and
  savedTreeParams; stateIsValid requires (m + 1) / 2 slope blocks for an
  m-record tree.
- Prediction replays flat trees through replayLinearLeaves,
  standardizing designated columns on the fly with the training
  constants and adding a row's terms as its test fit does
  ([`linearRowFit`](../../src/bartcore/linear_sums.hpp)), so saved-tree
  predictions match recorded test fits, to the bit where the compiler rounds
  the two loops alike and to rounding elsewhere.
- Mutation semantics: in-place predictor changes (setPredictor,
  updatePredictor, per-observation sweeps, setCutPoints) regather the
  covariates under the EXISTING standardization constants (calibration
  is sticky, like refreshCutsForColumn keeping the cut count); rollback
  regathers the restored values exactly. Whole-data setData
  re-initializes constants the way it rebuilds the cut grid and restates
  every coefficient, live and kept, in them, so each leaf stays the
  function of the raw covariates it was
  ([leaf-conversions.md](leaf-conversions.md)). Collapse merges average
  per coordinate.
  Because the constants are sticky, the chain state carries them
  (ForestStateData::leafCovariateCenters/leafCovariateScales, read by
  name and absent in older states), so a copy, a reload or a dead-pointer
  re-creation, which rebuilds over the updated values, restores the
  constants the live sampler kept. A warm start does not copy them: the
  donor's coefficients are restated in the destination's own
  ([leaf-conversions.md](leaf-conversions.md)).
- Every stage-2 refusal is lifted; xbart views remain the stage-4 item
  (ColumnStore views hold no raw covariates yet), and the bridge still
  instantiates only the constant leaf.

Stage-2 notes follow.
The leaf concept split into LeafModelCore plus Scalar/VectorLeafModel
shapes: the moves see only logIntegratedLikelihoodForNode, the constant
leaf keeps its scalar draw interface and code paths textually unchanged
(gates: equivalence identical draws, suite 2192/0, speed within noise),
and vector models write numParams() doubles per leaf with fits evaluated
per observation; Chain branches on L::hasVectorParams at compile time.
Deltas from the proposal discovered while landing:

- No arena-indexed sufficient-statistic blocks: (U'WU, U'Wz, z'Wz)
  accumulate per call over the node's index segment instead, the same
  O(n_leaf (q+1)^2) the Costs section already budgeted per score. Cached
  blocks would need snapshot/restore coupling with the moves' subtree
  rollbacks (Node's two scalars ride the existing snapshots; side
  storage would not) for a constant-factor win; revisit only if
  profiling demands.
- Missing leaf-covariate values enter at the standardized mean (zero)
  rather than erroring: composes with MIA, whose rules still route the
  missingness itself. A constant or all-missing designated column keeps
  sd 1 and degrades to an extra intercept the ridge absorbs.
- Posterior and prior draws fill coordinates in order, intercept first;
  empty leaves zero their block without consuming generator draws,
  matching the scalar path.
- Each chain owns its standardized covariate copy (n x q doubles);
  share through the sampler later if multi-chain memory matters.
- Stage-2 refusals (until the stage-3 formats): keepTrees, getState/
  setState, flattenTree/printTrees, predict from live or saved trees,
  and the whole raw-x mutation surface (setPredictor, updatePredictor,
  the per-observation sessions, setData, setCutPoints) refuse
  gracefully - rolled back, false, empty, or zeroed, never wrong.
- createSampler (facade.hpp) dispatches on options.leafCovariateColumns
  and validates the designation (in range, not
  categorical; null on failure). The bridge stays on
  createClassicSampler until stage 4: linking the second instantiation
  costs +65KB .so (442 -> 506KB, +15%), +0.5s on the bridge TU (2.9 ->
  3.8s), and its code-layout shift alone moved hot microbenchmarks 3-9%
  with no behavioral change, so the cost should land with the feature.
- Component tests check the marginal against an independently coded R
  reference (weighted/unweighted, children of a split, q = 2, and q = 0
  equality with the constant leaf), posterior draw moments against R,
  and end-to-end varying-slope recovery (unit slope on the active side,
  zero on the flat side) plus a sampled-k smoke test.

Original proposal follows.

## Engine

- IntegrableLeafModel widens from scalar arguments to node context: the
  leaf model scores a node from (data, tree, nodeIndex, y, weights, k,
  sigma^2) and computes/refreshes its own sufficient statistics.
  ConstantGaussianLeaf's implementation reproduces the current
  average/numEffectiveObservations/variance sequence exactly - the
  bitwise gate on constant-leaf fits.
- Node keeps its two cached doubles (the constant leaf's stats, also
  used by the empty-leaf veto and orphanChildren merging). The linear
  leaf maintains arena-indexed (U'WU, U'Wz, z'Wz) blocks in its own
  side storage, rebuilt where setNodeAverages runs today and refreshed
  by birth/refreshSubtree. Accumulation is one pass over the leaf's
  index segment reading q raw columns.
- Draws stay at tree granularity (sampleParametersAndSetFits): per leaf,
  posterior mean by the factor of the Model section (Cholesky above
  theta*, the square-root factor below) plus q+1 standard normals in the
  same order on either side. paramByNode
  becomes (q+1) doubles per node (flat vector, stride q+1). Fits change
  from set-to-constant to a dot product per member observation; test
  fits and predict route as today then evaluate b0 + b'u.
- The parameter-recovery-from-fits flows (predictor mutation, setData
  remapping, state restore) assume fits are constant within a leaf.
  Linear-leaf chains instead persist their parameters explicitly
  (per-tree paramByNode retained between sweeps, T x nodes x (q+1)
  doubles - small) and the recovery helpers dispatch through the leaf
  model.
- The k (chi) hyperprior update accumulates sum-of-squared parameters
  over every coordinate, with the leaf count scaled by q+1 - the same
  scaled-chi posterior since all coordinates share the scale/k prior sd.
  (Alternative if unwanted: refuse updateK with linear leaves at first.)
- Moves, tree priors, DART, and split machinery are untouched: they are
  already templated on the leaf model and only see branch scores.

## Formats

- FlatNode stays {variable, value, flags}. A leaf keeps its intercept in
  value (constant-leaf consumers degrade gracefully); the slopes live in
  a per-tree params array parallel to the pre-order leaves, appended to
  state as tree.params/saved.params (REALSXP, q doubles per leaf in
  pre-order, required for linear-leaf states, absent otherwise). Replay
  and prediction helpers take the params alongside the flat nodes.
- getTrees: leaf rows keep the intercept in value and gain one numeric
  column per leaf covariate, named beta.<column name>, NA on internal
  nodes (and on everything for constant-leaf samplers - the columns
  appear only when the model has linear leaves). plotTree prints
  "b0 + b1 u1 + ..." with signif()-rounded coefficients.
- Views (the xbart data handle) hold no raw x, but linear leaves need
  the raw leaf covariates: buildFromParent additionally gathers those q
  columns (plus their standardization constants), keeping views
  self-contained. Everything else about views is unchanged.

## R surface

- The leaf model is the node prior: dbartsPriors gains
  linear(columns, k = 2), accepted by node.prior everywhere normal(k)
  is; bart2 reaches it through its existing prior-object plumbing.
  columns is a character or integer vector naming predictor
  columns; with factors as categorical an unordered factor column is a
  single (rejected) column and an ordered one a single accepted column,
  while under indicators its dummies are ordinary ordinal columns and legal.
- xbart: linear leaves arrive through node.prior once views gather raw
  leaf columns; until then xbart rejects them with a clear error.
- Weights, probit, and logistic compose automatically: the working
  response and Polya-Gamma weights flow through U'WU like any weighted
  regression.
- bart keeps the frozen shim (constant leaves only).

## Costs

Per proposed move the branch score costs O(n_leaf q^2 + q^3) against
O(n_leaf) today; q is expected to be 1-4 (a treatment arm, a running
variable). Sampler<LinearGaussianLeaf> is a second template
instantiation; compile time and .so size are the bounded risk from
core-generalization.md and get measured at landing.

Below theta* a leaf pays a gather of its members into a scratch of
(n_leaf + q + 1)(q + 2) doubles and the reflections, 1.2 to 2.2 times the
Cholesky path's uncached score on x86 at q + 1 from 2 to 17 (the kernel
bench, benchmarks/kernels/linear_leaf_factor.cpp); above it the cost is
today's plus a pass over M's diagonal, a division and a compare per score
and draw, and fits at q = 1, 4 and 8 timed within the spread that code
layout alone gives. theta falls about as
1 / rows, so at the default k a gaussian leaf crosses near 240,000 rows and a
logistic one near 7 million (extrapolated, not run).

The rule_gibbs move scores every cut of a column from sums by code, a side's
U'WU and U'Wz being the node's less the other side's, and stops lower, at theta
1e-9 over the node ([3. Leaf models and families](nog-gibbs.md#3-leaf-models-and-families)).

## Gates

Constant-leaf behavior must be bitwise unchanged: full suite, the
equivalence compare (identical draws), speed benchmarks. New coverage:
a fixed-tree marginal likelihood and posterior draw checked against
independently coded R math; end-to-end recovery of a varying slope
(y = x2 * step(x1) + noise, leaf covariate x2); state round trip with
params; predict/getTrees consistency; probit and logistic smoke tests;
the chi-k accumulation if kept.

## Open decisions (Vincent)

1. Leaf covariate designation: this proposal says an explicit column
   set on the prior (linear(columns, k)), no all-columns default -
   right call? (All columns is reachable by listing them; with p large
   it is the expensive, original CGM-2002 formulation.)
2. Slope prior scale: standardized covariates with slope sd = intercept
   sd (scale/k). A slope.scale multiplier could be exposed later
   without breaking anything - start without it?
3. k hyperprior over all coordinates versus fixed-k-only at first.
4. getTrees reporting as beta.<name> columns - or would a single
   list-column or a separate attribute be preferable?
