# Multinomial softmax: design

Status: LANDED, 2026-07-15 (commit 4366677). The first multi-forest MODEL, and
the second consumer of the forest combiner (docs/design/forest-combiner.md).
K symmetric constant-leaf forests couple through a single-trial softmax
likelihood, augmented by an interleaved one-vs-rest Polya-Gamma cycle and pinned
by a likelihood-invariant level-centering move. The combiner
(MultinomialForestCombiner<L>, src/bartcore/combiner.hpp), the response family
(MultinomialResponse, src/bartcore/model.hpp), the K-forest chain constructor
and buildMultinomialForest (src/bartcore/chain.hpp), and the exact-posterior
gate (benchmarks/R/multinomial-exact.R) are all posterior-defining; creation is
internal, mirroring BCF's .Call surface. Scope: single-trial classification
(labels 0..K-1) and a fixed, sigma-free likelihood.

## The model

Category k gets its own forest f_ik = f_k(x_i); the K forests couple only
through the likelihood

    P(y_i = k) = softmax(f_i)_k = exp(f_ik) / sum_j exp(f_ij).

The forests are symmetric - one spec builds all K (MultinomialForestSpec,
src/bartcore/combiner.hpp) - rather than K-1 fit against a held-out reference
category. Symmetry buys exchangeability of the levels (no category is
privileged) and the ecosystem's shape: BART::mbart2, the closest precedent, is
fully symmetric with K-length variable counts and tree draws and a labeled
n x K probability output, and BART carries no coefficient table in which a
reference category's effect could hide. Every category then gets its own forest
and its own variable-count channel, so reporting is symmetric too. The price is
a per-observation additive non-identification of the raw f_ik (below), handled
by the centering move and sidestepped in all reporting by comparing the
identified probabilities. K-1-with-reference removes the invariance but makes
the reference category's reporting implicit and its variable counts asymmetric -
the wrong trade for a classification model whose deliverable is the K-vector of
probabilities.

## The interleaved Polya-Gamma augmentation

Category k's ONE-VS-REST conditional, given the other K-1 forests, is a binomial
logistic with linear predictor

    eta_ik = f_ik - C_ik,   C_ik = log sum_{j != k} exp(f_ij),

where C_ik is the log-sum-exp margin of the other categories. So
omega_ik ~ PG(1, eta_ik), and forest k sees working response
(y_ik - 1/2)/omega_ik + C_ik under precision omega_ik - the shipped logistic PG
machinery verbatim (ext_rng_simulatePolyaGamma; the construction in
LogisticResponse, src/bartcore/model.hpp), one binomial per category, with the
margin C_ik playing the role logistic's offset plays.

The augmentation is INTERLEAVED, not joint. The product of the K one-vs-rest
kernels integrates to a product of binomials, NOT the multinomial: each
omega_ik is a temporary latent valid only for category k's conditional, against
the margins it was drawn under. So omega_ik is drawn against the CURRENT margins
immediately before forest k's tree update, cycling the categories. A single
post-loop draw of all K omegas is not a valid Gibbs blocking: the one-vs-rest
kernels do not compose into a joint augmentation, and the batched form gives
forest k its working-response MEAN from fresh margins but its PRECISION from
stale ones - a Jacobi-style simultaneous update targeting the wrong invariant
distribution. Each omega_k is valid only against the margins it was drawn under.

The draw therefore lives in the per-forest pre-update hook drawForestGlue(f)
(src/bartcore/combiner.hpp), fired inside the sweep just before forest f's tree
update with the partially updated forests (0..f-1 new this sweep, f..K-1 old);
formForestResponse(f), called immediately after, reads the same margin and
omega through the combiner's own scratch. The base hook is a no-op consuming no
rng, so every additive combiner (BCF included) is bitwise unchanged - which is
how the hook landed without moving any existing draw.

The margins are formed as sums (formMargins, src/bartcore/combiner.hpp):
C_ik = s_i + log sum_{j != k} exp(f_ij - s_i), s_i the row's largest fit as the
sweep starts. The sum over j > k is formed for every k then, the sum over j < k
grows by a category at a time, and a margin costs one log, where merging log
sums in pairs takes an exponential and a logarithm a merge. A sum too small or
too large for its digits, the others some 665 below s_i or risen some 709 above
it, is formed in pairs. At K = 2 the margin is the other forest's fit itself.

Attribution: the interleaved one-vs-rest conditional cycle is Held and Holmes
(2006) and Polson, Scott and Windle (2013), section 4. Murray (2021),
"Log-Linear Bayesian Additive Regression Trees", is related work, not the
source of this construction - it augments with a per-observation normalizer
latent, a different device.

## Identification and the level-centering move

The softmax is invariant to a common per-observation shift of all f_ik (add the
same constant to every category's fit at observation i and the probabilities do
not move), so the raw f_ik are non-identified along a flat additive direction
the prior pins only weakly; left alone it mixes as a slow random walk. The
landed move pins ONLY the global, dataset-wide flat direction: a single scalar
shift c added to every f_ik at once, and ABSORBED UNIFORMLY - c/m_k onto every
occupied leaf of every one of forest k's m_k trees, plus c onto every totalFits
entry, which the next sweep's margins read. The residual roll's total =
sum-of-tree-fits invariant is therefore preserved to rounding
(m_k * fl(c/m_k) is not exactly c).

The conditional is exact in LEAF space, which is where the prior lives: each
leaf value is a priori N(0, s_k^2) with per-leaf sd s_k = nodeScale/(k sqrt(m_k)),
which is `leaf.scale_k / k` in code - `leaf.scale` already carries the
1/sqrt(m_k), so the combiner divides by k and nothing else (NOT N(0, tau^2) on
the total fit - that would treat the n*K fits as independent
prior draws and both over-count the precision and, worse, hand the move a mean
that subtracts the whole level every sweep). With L_k and S_k the count and value
sum of forest k's occupied leaves over all its trees,

  prec = sum_k L_k / (m_k^2 s_k^2),   num = sum_k S_k / (m_k s_k^2),
  c    = -num/prec + N(0, 1)/sqrt(prec).

Empty leaves are skipped (they carry no fit). Uniform absorption is also the
better mixing device than loading c onto a single tree, whose own constant-leaf
conditional is not shift-equivariant and pulls back against the move; at the
intercept-only configuration the draw reduces to an exact independence sampler
from the level's marginal N(0, tau^2/K). The move lives in afterCombine
(MultinomialForestCombiner<L>, src/bartcore/combiner.hpp), the post-loop
combiner move, for the softmax's flat direction what the removed BCF amplitude
rescaling move (dec-B127) was for the amplitude ridge.

The shift is GLOBAL, not per-observation, by necessity. A per-observation shift
- the naive reading of the invariance - is not representable by shared-leaf
trees: a per-observation vector added to the fits cannot be carried exactly by a
piecewise-constant forest, so the next backfit PROJECTS the mismatch, leaking
spurious variance into the identified log-odds and biasing the reported
probabilities (a Jensen-type bias, measured at 2-4 percent against the exact
gate). A dataset-wide shift is the one flat direction a forest carries exactly -
add c to every observation uniformly - so it moves only the non-identified grand
level and leaves every identified log-odds f_ij - f_ik untouched. The move is a
mixing device, not a correctness requirement: the identified probabilities are
unbiased at any variance of the non-identified level, and the exact gate passes
with the move disabled. It only collapses the level direction's random walk.

## How omega is drawn

Each omega_ik takes the per-row rule every Polya-Gamma family shares
([The per-row rule](approximate-draws.md#the-per-row-rule)), with shape b the
row's weight times its trials: the sum of its units, or of rejection draws of
the shape's pieces where those cost less.

It always takes it as a marked row does, a fresh draw and never the
accept-or-keep step from the last sweep's omega_ik. The step keeps PG(b, psi)
only when the value it starts from has that distribution given the fits. A
logistic row's omega has it: the trees that moved its psi were drawn given
omega, so omega's conditional given the new fits is PG(b, psi) at the new psi.
Forest k's trees were drawn given omega_ik, but the K - 1 forests updated after
it were drawn with omega_ik integrated out, given their own latents, so once
they have moved eta_ik the old omega_ik is no draw of PG(b, eta_ik) given the
fits. A step from it would be a partially collapsed sampler run in a wrong
order.

A draw that rounding leaves undecided is made again rather than left at the old
value, for the same reason, and is counted and warned of as in every family. So
omega is scratch of the sweep: no state records it, and a mask, new counts, a
category offset or a refused change leaves nothing to mark.

A row whose weight times its trials is 100 or more takes no omega. As in the
binomial model its latents make the likelihood normal in the category's own
log-odds eta_ik ([`GammaRowSet`](../../src/bartcore/gammarows.hpp)), and what
the normals are off by is made up for by a step that keeps or refuses the draws
of the category's trees as a whole. Category k's rows are drawn just before its
trees, and its step is taken before category k + 1's rows are drawn, so each
category's update is exact by itself. The level-centering move is outside every
step. A refusal turns round the order in which that category's trees are taken,
which its forest keeps and a state holds.

## Leaf-scale calibration

The identified quantity is a DIFFERENCE of forests: a pairwise log-odds
f_ik - f_ij has sd sqrt(2)*s for per-forest total-fit sd s. Anchoring that at
the shipped logistic calibration (log-odds prior sd pi*sqrt(3)/2 at k = 2) fixes
s = pi*sqrt(3)/sqrt(2). Concretely (src/bartcore/combiner.hpp,
src/bartcore/chain.hpp): the per-forest node scale is
nodeScale = pi*sqrt(3)/sqrt(2) ~ 3.8476 (MultinomialSpec::nodeScale), the
per-leaf scale is nodeScale/sqrt(numTrees) (buildMultinomialForest), and the
per-forest total-fit prior sd is tau = nodeScale/k, with k = 2 the default, so
tau = pi*sqrt(3)/sqrt(2)/2 ~ 1.9238 - the sd the exact gate reads. The centering
conditional reads the per-LEAF sd s = nodeScale/(k sqrt(numTrees)) = tau/sqrt(m)
instead, since that is the scale its prior term is written on; in code that is
`leaf.scale / k`, the 1/sqrt(numTrees) already being inside `leaf.scale`.

The margin C_ik makes the effective prior K-DEPENDENT: the softmax is a coupled
nonlinear map of the K forests, so no single per-forest scale matches the binary
calibration at every K. The K = 2 pairwise-log-odds anchor is exact only at
K = 2; at K >= 3 the same per-forest scale spreads its probability mass over
more categories and the implied prior on any one category's probability tightens
toward 1/K. The induced prior on a category probability p_1 - simulating f_k iid
N(0, tau^2), tau = pi*sqrt(3)/sqrt(2)/2, and softmaxing (4e6 draws, fixed seed):

    K   p1: q05    q25    q50    q75    q95    P(p1 > 0.9)
    2      0.011  0.138  0.501  0.863  0.989      0.210
    3      0.005  0.050  0.216  0.588  0.937      0.076
    5      0.002  0.019  0.084  0.294  0.785      0.020

The mean of p_1 is 1/K by symmetry at every K; the median falls below it (the
distribution is right-skewed) and the tail mass above 0.9 thins as K grows. The
K-dependence is inherent to the coupled prior, not a defect of the anchor.

## The exact-posterior gate

benchmarks/R/multinomial-exact.R, in the single-tree enumeration style of
benchmarks/R/bcf-exact.R and categorical-exact.R. Its header lists all of its
arms; the first three are below, each matching the sampler's posterior mean of
the IDENTIFIED softmax probabilities to a closed-form quadrature, to Monte Carlo
error; the raw f_ik are compared never, and no arm fixes a forest to zero (that
would zero Var(f_K), break exchangeability, and compare against the wrong
posterior).

Arm 1, intercept-only K = 3. A constant predictor admits no valid cut points, so
every tree stays a root and each forest is a single leaf. The quadrature
integrates the sampler's actual symmetric N(0, tau^2)^K prior with the level
marginalized analytically: the induced prior on the differences
d_k = f_k - f_K (k = 1..K-1) is a CORRELATED Gaussian with covariance
tau^2 (I + 11') - each Var(d_k) = 2 tau^2, each Cov(d_k, d_j) = tau^2 - integrated
by 2-D quadrature. This gates the margin formation and the coupling in isolation
from tree growth.

Arm 2, K = 2 == logistic, and INTERCEPT-ONLY. The two-category multinomial
matches the shipped logistic sampler DISTRIBUTIONALLY (the two consume the rng
differently - K forests plus interleaved PG plus centering versus one forest - so
the match is distributional, not draw-for-draw). This is the only exact equality
with logistic, and only at intercept: the K = 2 multinomial log-odds is f1 - f0,
a DIFFERENCE of two m-tree ensembles, while logistic's is a SINGLE m-tree
ensemble; the two share the prior covariance at the sqrt(2) calibration but not
the function-space prior, so with a covariate they differ. Covariate K = 2 tree
growth is gated by arm 3, not by a logistic equivalence.

Arm 3, covariate-dependent K = 3. One binary categorical predictor (two cells),
one tree per forest; the joint tree space (each forest a root or a two-cell
split, 2^K combinations) is enumerated and integrated by nested per-cell
quadrature over the difference-space Gaussian - the only exact gate on tree
growth under softmax for K >= 3. Failure of any arm means the softmax coupling,
the interleaved PG draw, the centering move, or the margin formation is wrong;
the tolerances bound MC plus quadrature error and are never widened to pass.

## The surface

Creation runs through C_dbarts_bartcore_create's "multinomial" dispatch arm
-> createMultinomialDataHolder -> createMultinomialCountsHolder
(src/R_interface_bartcore.cpp), which builds a MultinomialSpec and calls
createMultinomialSampler (a single ConstantGaussianLeaf instantiation, as BCF);
data@counts and both category offsets ride the data object's own slots.
The public entry is bart2(family = "multinomial") (R/bart.R): a factor
response, K from levels(y), the level names threaded onto every K-shaped
output, probability-scale generics with an argmax class convenience, and a
fit class of its own (bartMultinomial) so no single-forest generic misreads
the K-widened arrays; its fit path reproduces the internal pattern bit for
bit (test-multinomial-surface.R pins it). Unsupported surface is refused by
name, never silently reshaped: weights and the latent type always, and a
flat offset - it is the softmax's own null direction (a common
per-observation shift) and is identically inert. The host sampler bart2
builds to resolve its own tree prior is discarded after
buildMultinomialSampler copies only power/base/proposal-probability fields
out of it, so DART (`split.probs = dart()`),
split.probs, monotone, and variance are refused by name too, rather than
silently reaching no K-forest engine slot. interactions() and blocks() are
not refused: MultinomialForestSpec carries both and
Chain::buildMultinomialForest installs them on every category forest
(dec-B181), gated by a constrained arm of the multinomial exactness gate. An n x K numeric matrix
offset IS accepted (landed with the mutation channel below,
docs/plans/archive/multinomial-counts-mutation.md S5): a creation-time argument on
bart2's one-shot fit, threaded to the internal creator's own offset
argument rather than to the host sampler's flat one. offset.test takes an m x K matrix for the m fit-time
test rows and is installed through the sampler's category test offset
channel; omitted beside a training offset, whose rows are the training rows,
it is asked for, whatever the number of test rows (dec-B976), and
offset.test = offset says they are the training rows. yhat.test then
equals predict(fit, test, offset = offset.test) draw for draw.
Test data at creation and out-of-sample prediction under keepTrees are
both supported (below).

- The response is an n x K nonnegative integer count matrix with row
  sums n_i >= 0 (trials): category k's one-vs-rest conditional is
  binomial(n_i, sigmoid(eta_ik)), augmented by omega_ik ~ PG(n_i, eta_ik)
  ([How omega is drawn](#how-omega-is-drawn); landed
  2bd34db, docs/plans/archive/multinomial-counts.md). Single-trial labels
  (a factor or character vector) enter as a one-hot counts matrix with unit
  trials, whose draw is one unit at any log-odds; K is the level count on the
  label entry and the column count on the count entry. A bare number or logical names no category and
  is refused at dbarts() as bart() refuses it (dec-B536). An empty row
  (n_i = 0) is accepted at creation and through $setResponse, and the first
  in a session warns. Its likelihood
  factor is the constant 1 - PG(0, .) is the point mass at 0 and
  y_ik - n_i/2 = 0 - so the coupling composes it into its global
  active-row mask ([Per family](active-rows-mask.md#per-family)): no
  latent is drawn and no forest's sufficient statistics see it,
  while it keeps its leaf occupancy - it is a member for the empty-leaf
  veto, as any row is - and reports K probabilities, as glm
  keeps a fitted value at a zero-weight row. Its log-likelihood is 0 in
  every draw, its response residual -p (observed 0, glm's convention),
  and a fit with added empty rows is close to the fit without them and
  not equal to it: a category forest may hold a leaf of only empty rows,
  whose value is a draw from the prior. K = 2 counts reduce to
  binomial(n_i, p) distributionally (not bitwise - two forests, a
  different draw stream). The counts (or labels) are the response, so
  the host sampler's own response is ignored. Real-shape (non-integer)
  counts and case weights stay out of scope for the same real-shape PG
  gap; whole case weights are counts of the rows (below).
- The run's train channel is the n x K x n.samples softmax probabilities, the
  identified deliverable (combinedFits writes the K location-major channels,
  log-sum-exp-safe). Per-category function values and split counts read through
  the per-forest methods $getForestFits / $getForestVariableCounts
  (1-based forest = category). The fit also carries a per-sample per-category
  variable-count channel: bart2(family = "multinomial")$varcount is
  (n.chains x) n.samples x p x K, levels on the K margin and predictor names
  on the p margin, mirroring every other K-shaped fit field.
- The formula interface (bart2(y ~ x1 + x2, data = df, family =
  "multinomial")) is accepted beside the matrix interface (landed
  2026-07-17, docs/plans/archive/multinomial-formula.md); family = "multinomial"
  is never auto-detected from a factor response - a multi-level factor
  left-hand side under any other family setting is untouched by this and
  still whatever it did before (an error, from dbartsData's own
  response-to-numeric coercion; amended by dec-A110: under family = "auto",
  bart() and dbarts()'s matrix interface read an n x K count matrix, K >= 3
  of non-negative whole numbers, as multinomial, and a 2-column matrix is
  refused naming both readings). The response is pulled via
  model.frame/model.response with NO type coercion: dbartsData's own
  formula ingestion cannot be reused for this, since it coerces the
  response to numeric and would discard a factor's levels or a
  cbind(...) matrix's column names. A factor left-hand side routes to
  the label path (K and levels(y) as above); a cbind(c1, ..., cK) ~ x
  left-hand side (the glm binomial idiom) routes to the count path
  above, K and levels from the cbind column names. The right-hand side
  is handed to the host sampler build as the term-labeled predictor data
  frame, uncoded: dbartsData's own data-frame-as-x.train branch codes
  it, choosing the categorical or indicators builder via 'factors'
  exactly as any other family's formula fit does, which is what threads
  term.labels/factor.levels onto the host sampler's data@x and lets
  predict.bartMultinomial's validateXTest code a data.frame newdata - no
  separate terms/xlevels retention was needed. A formula fit reproduces
  the equivalent matrix fit bit for bit at the same seed, the
  reproduction gate extended to the formula surface
  (test-multinomial-surface.R).
- Test data supplied at
  creation (x.test, wired by createMultinomialCountsHolder before the run) flows to
  all K forests, and combinedTestFits (MultinomialForestCombiner<L>,
  src/bartcore/combiner.hpp) blends their totalTestFits into the same K
  softmax combinedFits already applies to totalFits, reported in the run's
  test channel (yhat.test, same shape as train). The level-centering shift c
  is common to every forest and is NOT applied to totalTestFits (afterCombine
  leaves it alone); softmax invariance to a common per-observation shift (the
  identification section, above) makes the blend correct without touching it.
  An n x K category offset moves the reported train blend the same way
  (below), and its nTest x K test twin moves combinedTestFits identically -
  both entering the raw fits before the softmax, never the response
  model's own (flat, and refused for that reason - see below).
  Predictors and test rows may be sparse or mixed, as on a single forest
  (test-sparse-forests.R).
- Out-of-sample prediction (predict.bartMultinomial, R/generics.R) replays the
  K forests' saved trees at newdata into the same K-location slab and
  softmaxes it through the same map, coding newdata through the same
  training-level validation as creation; it requires the fit built with
  keepTrees (refused otherwise, mirroring predict.bart's own guard) - the
  multinomial chain constructor gained the saved-tree initialization it had
  silently lacked, so keepTrees now actually allocates storage on this path.
  Predicting at the fit-time test matrix reproduces the run's test channel
  bitwise, since both sum the same saved per-forest leaf fits through the
  same softmax. The bitwise fixture (benchmarks/R/multinomial-equivalence.R)
  records five channels: train, per-category forestFits, per-category
  varcount, the per-sample per-category run varcount, and test.
- The log-likelihood channel stays flagged undefined
  (logLikelihoodIsDefined() false): storeSample scores one forest's fits
  through response_->computeLogLikelihood, which cannot see the K-blend -
  BCF's exact NaN-flag choice, untouched by this arc.
- Two mutation channels (public since the mutation arc's S2+S3, the count
  matrix through `$setResponse` since dec-B628, `$setCategoryOffset` /
  `$setCategoryTestOffset`, on an
  ordinary dbartsSampler built by `dbarts(family = "multinomial")`; still
  reachable as the internal `bartcore*` entries a bart2 handle drives;
  docs/plans/archive/multinomial-counts-mutation.md) are the exceptions to an
  otherwise-refused whole-data swap. bartcoreSetCounts replaces the n x K
  count response at fixed n and K (n and K cannot change on a live
  sampler); the trees carry over, refitted against the new counts on the
  next sweep, exactly as a single-forest setResponse leaves them.
  bartcoreSetCategoryOffset / bartcoreSetCategoryTestOffset install or
  clear an n x K / nTest x K category offset entering the raw fits BEFORE
  the softmax - never a leaf value, and never ResponseModel::offset(),
  which storeSample adds AFTER the K-blend and would push reported
  probabilities off the simplex (the mistake docs/plans/
  multiforest-mutation-gaps.md hole H1 measured). Both channels are gated
  by the presence of the counts coupling's own interface
  ([`CountsCoupling`](../../src/bartcore/capabilities.hpp); K read off
  numReportedLocations), never by supportsResponseMutation, whose
  re-derive-everything-from-y-and-w contract the borrowed count response
  cannot satisfy. Out-of-sample prediction takes its own nNew x K offset
  argument per call rather than reading either resident offset - a
  row-count coincidence between the predicted rows and a resident offset's
  rows is not consent - and refuses a no-offset call outright while
  EITHER resident offset (train or test) is installed, rather than
  silently reporting the offset-free surface; an explicit all-zero matrix
  asks for that surface on purpose. setData takes a whole data object
  whose response is the n x K count matrix, or a factor read as one
  trial per row, n free: its columns or labels are matched to the
  categories by name, with both category offsets, and
  every category forest is replaced as a one-forest sampler's forest is,
  live splits moving to the new grid by value, saved ones kept as stored,
  and a column's first missing value drawing its directions once over all
  forests; data carrying neither are refused, and so is a label the
  sampler lacks. Creation builds from a factor data object too, its
  levels the categories. A flat setResponse or setOffset stays refused
  (refuseMultiForestResponseMutation): multinomial never opts into
  supportsResponseMutation, so the refusal messages point at the channels
  above by name. Case weights are whole counts of the
  rows (frequency-weights.md): a row of count w draws PG(w_i n_i, .) with
  kappa w_i (y_ik - n_i/2), a count of 0 composed into the effective mask
  beside the zero-trial rows; setWeights takes them at either updateScale,
  deriving nothing, and a non-integer weight stays refused, having no
  exact sampler.
  bartcoreForestFits (a forest's per-observation totalFits) stays
  OFFSET-FREE under either report; softmax_k(bartcoreForestFits(bc, k) +
  offset[, k]) reproduces the reported channel, not
  softmax_k(bartcoreForestFits(bc, k)) alone. The predictor-mutation
  family (setPredictor, updatePredictor, the per-observation sessions,
  setCutPoints) is unguarded by forest count - the multiforest-predictor-
  mutation arc opened it for every multi-forest sampler, multinomial
  included, out of this arc's scope - and so is the TEST predictor family.
- State carries NO combiner wire blocks. The K forests serialize through the
  existing per-forest tree list (any length), and the multinomial combiner
  overrides neither serializeGlue nor restoreGlue - it serializes nothing. omega
  is a per-sweep latent redrawn against whatever margins the restored forests
  present (the interleaved draw seeds omega_k against restored forest k on the
  first restored sweep), so restore is STRUCTURAL, not bitwise - matching the
  interleaved draw's own semantics and the structural-restore contract every
  sampler follows. This is why a non-BCF combiner need not always carry glue
  state, correcting the blanket implication in
  docs/design/forest-combiner.md.

- **`$getLatents()` reports nothing, by a DECIDED decline** (VD 2026-08-20,
  the multinomial mutation arc's fork B1). The K x n omega matrix IS drawn
  every sweep, and r-c-division clause 4 defaults to read/write symmetry, so
  the NULL is recorded here rather than left as an accident. The reason is
  the model's, not the plumbing's: each omega_ik is an interleaved
  ONE-VS-REST augmentation variable, refreshed against a margin the other
  K-1 forests move within the same sweep, so a host reading it between
  sweeps reads a quantity whose conditioning it cannot reproduce, and every
  composition recipe reaches the same posterior through the fits and the
  category offset without touching it. The decline is scoped to the
  AUGMENTATION families - the PG-type omega/precision channels, meaningless
  marginally - and says nothing about the location-valued latents: probit's
  and ordinal's z, and AFT's documented imputed log-time, are reported as
  they always were. Building a combiner-side latents() stays a priced,
  post-RC door.

## No probit path

BART's multinomial precedent (BART::mbart) exposes both a probit (pbart) and a
logit (lbart) latent path as a user choice. This model is PG-softmax only - a
deliberate performance carve-out, a one-way door taken knowingly. The softmax is
one coupled likelihood served by a single augmentation mechanism (the
interleaved one-vs-rest PG), reusing the shipped PG(1, .) sampler and the
weighted-conjugate kernels verbatim. A multinomial probit would instead need
truncated multivariate-normal latent utilities and a covariance sampler -
per-category latent truncation machinery reusing none of the PG code. A probit
path is not precluded: it could live behind the same combiner seam, a probit
combiner drawing its own latents in drawForestGlue, if it is ever wanted. It is
simply not built.
