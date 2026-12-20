# The shared level move between a forest and group intercepts

Status: BUILT 2026-12-11, dbarts half (plan [level-shift-capi.md](../plans/level-shift-capi.md), slice S1); the
stan4bart half (S2) is built and landed. Widened to a logistic response 2026-12-13 (stan4bart's logistic-family
plan, slice S0), derived in "A logistic response" below. This note says what the chain view's `drawSharedLevelShift` must do to leave
the joint posterior invariant and proves it, in the shape built; it does not argue for the move. The derivation
was checked by two independent referees before the build.

## Exactness

The construction is published: the generalized Gibbs step on a group of transformations (Liu and Sabatti
2000, Theorem 1). Their section 4.1, a Gaussian state-space model y_t = mu + theta_t + e_t with AR(1)
states theta_t, uses the same kind of translation, (mu - g, theta + g), drawn from its exact conditional;
it is a common level traded against latent states, not group effects. What is ours is the composition: the
group acts on the engine's leaves and on the caller's standardized effects at once, its directions are set by
conditioned variables on a space whose dimension varies with the trees, and the draw is split between two
programs that each see only their own side. The engine half shares the per-tree factors of
[`Chain::drawLevelShift`](../../src/bartcore/chain.hpp), whose zero-sum step is the slice S = 0 of this one;
both read them through [`Chain::accumulateLevelFactors`](../../src/bartcore/chain.hpp) and split a total with
[`Chain::drawLevelSplit`](../../src/bartcore/chain.hpp).

**The entry.** The code that runs the BART sampler inside a larger sampler (the caller below; stan4bart is the
one consumer) calls it from its sweep hook, once per parametric step, on the chain the hook was handed:

    int (*drawSharedLevelShift)(dbarts_chain_view* view, double precision, double location, double* shift);

a member of DBARTS_CHAIN_VIEW_OPS in [`dbarts.h`](../../inst/include/dbarts/dbarts.h). precision and location
are the caller's Gaussian factor on the shift, defined below, in original response units (the probit latent's,
or the log-odds for a logistic response). On DBARTS_OK the engine has drawn the shift, moved the leaves and the training fits, lowered
the chain's own offset by the same amount, and written to *shift the amount S (original units) by which the
forest's fit rose on every training row; the caller lowers its level by exactly S. It is a view operation, not
a DBARTS_C_API_LIST entry: stan4bart runs a whole phase in one dbarts_sampler_run with its parametric step
inside the hook, and every dbarts_sampler_* entry is refused during a run.

**The target.** The state is x = (T, mu, k, theta, zeta). T = (T_1, ..., T_m) are the forest's tree
structures. A leaf of a constant-leaf tree is occupied when at least one training row reaches it, kept by
the mask and of positive weight or not ([`Tree::leafIsEmpty`](../../src/bartcore/tree.hpp) false, which counts
every row routed to the node); the occupied leaves L_t of tree t carry the coordinates mu_tl, on the engine's
internal scale. An empty leaf is not a coordinate: the leaf draw writes 0 there and draws nothing. k is the leaf
prior's k (fixed or drawn). theta is the caller's parameter vector in its own chart; for stan4bart it is the
sampler's unconstrained position, whose random-effect part is z, one vector z_gj of length p_g per level
j = 1..K_g of block g, with b_gj = T_g z_gj and T_g the block's lower-triangular factor, a function of the rest
of theta (tau, the decov parameters and, for a continuous response, the residual sd). zeta are the latents of a
latent family (probit; a logistic response's are treated in their own section), absent otherwise. With rho =
fitScale (the range for gaussian, 1 for probit and logistic) and kappa = fitShift, the forest's fit in original
units on training row i is

    f_i = rho sum_t mu_{t, l_t(i)} + kappa,

l_t(i) the leaf of tree t that row i reaches. The caller's part is eta_i = X_i beta + Z_i b and the user
offset is o_i. The target is proportional to

    p(T) prod_t prod_{l in L_t} N(mu_tl; 0, s_tl^2) p(k) h(theta) prod_i lik_i(f_i + eta_i + o_i)

where s_tl = lambda g_t / k is leaf l's internal prior sd (lambda the leaf scale, g_t tree t's factor under
blocks(); the monotone leaf is treated below), h is the caller's prior density in its chart with its
Jacobians, of which the part in z is prod_{g,j} N(z_gj; 0, I), and lik_i is row i's likelihood term: for a
gaussian response the density with the row's weight as a precision, for probit the augmented term
p(zeta_i | f_i + eta_i + o_i) p(y_i | zeta_i); a row out of the likelihood (weight 0, or masked) contributes 1.
Every lik_i reads the forest and the caller only through the sum f_i + eta_i + o_i; its other arguments (the
residual sd) are parameters the move holds. h reads z only through its N(0, I) term and through b (stan4bart's
parametric model: z enters b and the term -z'z/2 and nothing else). The forest's prior does not involve theta,
and the caller's prior does not involve the forest. This is the joint stan4bart's two blocks sample under
offset_type "default": the BART sweep draws the forest from its conditional given the caller's part plus o as
offset, and the parametric sampler targets h times the likelihood given the forest's fit plus o as offset. The
move is exact relative to that joint, and only there.

**Level directions.** A random-effect block g has a level direction v_g in R^(p_g) when r_gi' v_g = 1 for
every training row i, r_gi being row i's block design row (lme4's Z restricted to block g and row i's level).
A block with an "(Intercept)" column has v_g = e_(that column) (lme4 puts it first, so e_1); a block
`(0 + f | g)` on a factor f has v_g = (1, ..., 1); a block with no constant in its design's span,
`(0 + x | g)`, has none and sits out. Every training row belongs to exactly one level of each grouping
factor. Let G be the blocks the caller moves (any subset of those with a level direction) and E the
eligible trees (below).

**The group.** H = {(c, d) in R^|E| x R^|G| : rho sum_t c_t = sum_g d_g}, a vector space of dimension
|E| + |G| - 1, acts by

    gamma_(c,d)(x):  mu_tl -> mu_tl + c_t   for every l in L_t, t in E;
                     z_gj  -> z_gj - d_g w_g  for every level j of block g in G,  w_g = T_g^-1 v_g;

and fixes every other coordinate. Everything the action reads - the structures and so L_t, the eligible set,
v_g, rho, and T_g (a function of coordinates the action fixes) - is unchanged by every gamma, so
gamma_(c',d') gamma_(c,d) = gamma_(c+c', d+d'), gamma_0 is the identity and the inverse is gamma_(-c,-d): a
group of transformations isomorphic to (H, +), locally compact, abelian and so unimodular, with Haar measure
Lebesgue measure on H in any linear coordinates (any two differ by a constant factor). The state space
changes dimension with the trees, but every gamma fixes T, so it maps each tree configuration's component
onto itself. On a component, with base measure Lebesgue on (mu, k, theta, zeta), gamma is x -> x + B(u)(c, d)
with B depending only on fixed coordinates u, so its Jacobian matrix is unit triangular and |J| = 1. Liu and
Sabatti's Theorem 1 then applies on each component under counting measure on T times that Lebesgue measure,
and the step is the mixture over components: drawing (c, d) from

    p_x(c, d) proportional to pi(gamma_(c,d) x)

with respect to Lebesgue measure on H, and moving to gamma_(c,d) x, leaves pi invariant. Their proof needs
only J_(g g')(x) = J_g(g' x) J_g'(x), which a group action has, and p_x proper, shown below.

**The fit moves by exactly S.** Row i reaches exactly one leaf of each tree, and that leaf is occupied
because row i reaches it. So under gamma_(c,d), f_i rises by rho sum_(t in E) c_t = S on every training row,
in the likelihood or not. Z_i b changes by sum_g r_gi'(-d_g v_g) = -sum_g d_g = -S, since each block's
coefficients for row i's level move by -d_g v_g (b = T_g z, T_g (-d_g w_g) = -d_g v_g). So f_i + eta_i + o_i
is unchanged on every row, and with it every lik_i, for the families the operation accepts (gaussian with
normal errors, any weights and offset; probit, whose weights are 0/1 only and whose latents zeta are held and
whose augmented term reads the same sum; and a logistic response, below). The latents need no redraw: the move
holds them, and their density given the sum is unchanged.

**The conditional along the orbit.** Only the occupied leaves' prior and the N(0, I) term of z move:

    log p_x(c, d) = const - 1/2 sum_(t in E) sum_(l in L_t) (mu_tl + c_t)^2 / s_tl^2
                          - 1/2 sum_(g in G) sum_j |z_gj - d_g w_g|^2
                  = const - 1/2 sum_t P_t (c_t - m_t)^2 - 1/2 sum_g omega_g (d_g - a_g)^2

restricted to H, with, for tree t (internal units) and block g (original units),

    P_t = sum_(l in L_t) 1 / s_tl^2,   m_t = -(sum_(l in L_t) mu_tl / s_tl^2) / P_t,   v_t = 1 / P_t;
    omega_g = K_g |w_g|^2 = K_g v_g' Sigma_g^-1 v_g,
    a_g  = sum_j w_g' z_gj / omega_g = v_g' Sigma_g^-1 bbar_g / (v_g' Sigma_g^-1 v_g),   u_g = 1 / omega_g,

Sigma_g = T_g T_g' and bbar_g the mean of b_gj over the block's K_g levels (w_g'z_gj = v_g'T_g^-T T_g^-1 b_gj).
For a scalar intercept block, T_g = sd_g, omega_g = K_g / sd_g^2 and a_g = bbar_g; for an intercept with
slopes, a_g = bbar_g1 - Sigma_(1,-1) Sigma_(-1,-1)^-1 bbar_(g,-1), the intercepts' mean adjusted for the
slopes' mean. In a centered chart (b_gj ~ N(0, Sigma_g) sampled directly, b_gj -> b_gj - d_g v_g) the
Jacobian is again 1 and the same omega_g and a_g come out, as they must: the two charts differ by a linear
map with constant Jacobian.

The density on H is a product of independent Gaussians, c_t ~ N(m_t, v_t) and d_g ~ N(a_g, u_g), restricted
to the hyperplane rho 1'c = 1'd. Write S_int = 1'c (internal) and S = rho S_int = 1'd. In linear
coordinates (S_int, the zero-sum part of c, the zero-sum part of d) the density factorizes: for independent
X_t ~ N(m_t, v_t), X - v (1'X)/(1'v) is independent of 1'X (their covariance is v_t - v_t V / V = 0, V =
1'v), so the conditional of c given 1'c = s is the distribution of X - v (1'X - s)/V, and the integral of the
product over the fiber {1'c = s} is a constant times the N(sum m_t, V) density at s; the same holds for d.
The marginal of S_int is therefore proportional to N(S_int; M, V) N(rho S_int; A, U), M = sum_t m_t, A =
sum_g a_g, U = sum_g u_g, which is Gaussian in S_int with

    precision  Pi = 1/V + rho^2 omega_h,      mean  (M / V + rho omega_h A) / Pi,      omega_h = 1 / U.

It is proper whenever E is not empty, Pi >= 1/V > 0, and also at omega_h = 0. The exact draw from p_x is:

1. (engine) S_int ~ N(mean, 1/Pi);
2. (engine) X_t ~ N(m_t, v_t) independently for t in E, c = X - v (1'X - S_int) / V; S = rho 1'c;
3. (caller) Y_g ~ N(a_g, u_g) independently for g in G, d = Y - u (1'Y - S) / U; with one block, d = S.

Steps 2 and 3 are conditionally independent given S because the density factorizes into a forest part and
a caller part on each fiber. So the caller hands the engine its factor on the total, in original units,

    precision = omega_h = (sum_(g in G) 1 / omega_g)^-1,      location = A = sum_(g in G) a_g,

computed from its state at the call. The engine converts it to internal units inside Pi and the mean above
(precision times rho^2, location over rho), draws steps 1 and 2 from the chain's own generator, one normal
for S_int and then one per eligible tree in tree order, adds c_t to every occupied leaf of tree t, adds the
applied sum fl(1'c), summed in tree order, to totalFits on every training row, and returns S = rho fl(1'c)
(in algebra 1'c = S_int; returning the applied sum keeps both sides moving by the same number to rounding).
The caller then draws step 3 from its own generator with the same (a_g, u_g) and moves z. Steps 1 and 2 need
|E| + 1 normals and step 3 |G| (none when |G| = 1), from per-chain generators, so the draws do not depend on
the thread count.

Within a tree the shift is uniform because every row of a leaf must move by the same amount; across trees,
other splits are valid too, each a smaller group: c_t = S_int v_t / V (one direction, the same marginal of
S_int) and the uniform S_int / m that
[`MultinomialForestCombiner::afterCombine`](../../src/bartcore/combiner.hpp) uses. Step 2's random split is
the largest block, containing the zero-sum step `drawLevelShift` takes. The caller may likewise use one call
per block, passing (omega_g, a_g) and moving that block by d_g = S, each call a valid move on the subgroup
|G| = 1, provided its state is updated between calls; what it may not do is pass a factor for one set of
blocks and move another.

**Which trees are eligible, and the leaves that move.** A tree is eligible when its obs-to-leaf map is
current (not marked stale), every occupied leaf's prior sd passes `sd > 0` (a NaN or zero sd sits the tree
out), and, for the monotone leaf, it has no empty leaf. Staleness comes only from a prior draw or a reset the
caller asks for and clears at the tree's next visit, so it is history, fixed by the call sequence and
independent of the state; the other two read the structure and k, which the action fixes. A stale tree's
leaves and its part of totalFits are left alone, so the identity "totalFits minus the eligible trees' fits"
is unchanged by the move whatever the stale tree's cache holds. If E is empty the forest cannot move, the
conditional of S is a point mass at 0, and the entry writes 0 without a draw, which is the identity kernel.

The occupied set is the same predicate the leaf draw uses to pin an empty leaf at 0 and the k statistic
uses to skip it, so the leaves the move shifts are exactly the leaves that are coordinates. A leaf holding
only masked or zero-weight rows is occupied: it is drawn from its prior (its posterior with no data), it
carries a prior factor, and it moves, so f rises by S on its rows as on every other; its P_t term is in
the sum. Skipping empty leaves is exact: an empty leaf is not a coordinate of x, the pin stores 0 there,
and leaving it at 0 keeps the stored state equal to what the pin says. In the states where an empty leaf
holds something else (after the caller's prior draw of the leaves), it is inert: no training row reaches it,
the sweep rewrites every leaf before it writes a test fit, and saved trees are flattened after the sweep, so
nothing reported reads it, shifted or not.

**The monotone leaf.** Given T_t and k its leaves, empty ones included, are independent N(0, s_tl^2)
restricted to the cone C(T_t), with s_tl = c lambda / k for a leaf with a constrained neighbor and lambda /
k otherwise ([`MonotoneConstantGaussianLeaf::priorSd`](../../src/bartcore/model.hpp); c is its cInflation),
times 1/Z_T under the "leaf" prior. The engine reads the sds through the per-tree seam
[`MonotoneConstantGaussianLeaf::priorSdsForTree`](../../src/bartcore/model.hpp), which builds the tree's
geometry once and takes each leaf's constrained verdict from
[`monotoneBoundsFromGeometry`](../../src/bartcore/model.hpp). That routine reads mu, but only for the bounds,
which the seam discards; the verdict is set by the geometry's relations alone, before any value is read, so
s_tl is a function of (T_t, k). C(T_t) is a set of order relations mu_a <= mu_b between pairs of the tree's
leaves, unchanged when every leaf of the tree moves by c_t; Z_T depends on (T_t, k) only. Empty leaves of a
monotone tree are coordinates (they carry drawn values the cone ranges over), so an occupied-only shift
could leave the cone and would not be a translation of all the tree's coordinates: such a tree sits out,
as in the zero-sum step. A tree with no empty leaf has L_t = all its leaves, its factor along c_t is exactly
N(m_t, v_t), and the cone indicator is 1 along the whole orbit. (The alternative, moving every leaf of every
monotone tree, empty ones included, with P_t over all of them, is equally exact and loses no tree; it changes
what a test row in an empty leaf reads, which the sit-out rule does not.) The monotone draw holds k fixed,
which the move needs no more than the plain leaf.

**Fixed effects carry no level direction.** stan4bart centers every column of its fixed-effect design
(column means, on every route) and passes the centered matrix to the parametric model. So 1'X = 0, and
X beta = s 1 forces s n = 0: no fixed-effect coefficient vector moves the linear predictor by a constant,
under `0 + factor` or any other formula and any weights, and no fixed-effect prior (normal, t, Cauchy) enters
the conditional. Under `0 + factor` the centered design is rank-deficient, so the coefficients' sum is a flat
direction of the likelihood held only by beta's prior; that ridge is inside the parametric block and does not
involve the forest. With QR = TRUE on such a design the fit never samples: stan4bart's QR solve stops with
"singular matrix 'a' in solve". A group-level covariate in X is confounded with the random intercepts, a
ridge inside the parametric block.

**A second flat direction, for mixing only.** The subgroup above is not every flat direction that moves the
forest. When an occupied leaf's rows are exactly the rows of some whole groups of a block with a level
direction (a tree split on a group-level covariate), raising that leaf by e and lowering those groups'
intercepts by e (z_gj -= e w_g for those j only) also leaves every f_i + eta_i + o_i unchanged. The move does
not draw along it. Exactness needs no direction to be drawn, so the claims here stand; whether that direction
mixes slowly is an empirical question, not a correctness one.

**Composition.** The kernels of one iteration are applied in a fixed order, each leaving pi invariant, so
their composition does. The move must see the current state of both sides and leave neither side's caches
describing a state other than gamma x:

- Placement: at the top of the hook's parametric step, before stan4bart's ridge move and the parametric
  transitions. Not after the parametric run: the BART offset is read from the row that run just wrote, so a
  move after it would hand the engine an offset from the pre-move intercepts against moved leaves.
- Engine, written by the operation: the occupied leaves and totalFits (an additive cache update, allowed by
  the rule [`ForestCombiner::afterCombine`](../../src/bartcore/combiner.hpp) states and
  [`Chain::assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp) checks). Read later and already
  consistent: the sweep rebuilds tree 0's residual as y_w - totalFits + mu_0[leaf] on both the stock and the
  fused path, so no residual is carried across sweeps; node statistics and the k statistic are recomputed in
  the sweep; test fits are zeroed and rewritten on every recorded sweep before the draw callback reads them;
  saved trees are flattened after the sweep; the probit latents are drawn after the hook from totalFits plus
  the offset; the engine's own zero-sum level step and the probit and collapsed rescaling moves run after the
  hook and read the moved leaves and totalFits.
- Engine, the offset: the working response y_w is built from the response and the offset installed. The
  operation lowers the chain's own offset by S itself, into the per-chain buffer `setOffset` writes, and
  rebuilds y_w with the response transform held, as
  [`ChainView::setOffsetHoldingScale`](../../src/bartcore/chain.hpp) does. So the call alone leaves the
  engine's fit plus offset unchanged on every row, and a hook that shifts and returns without an offset write
  leaves the engine's likelihood where it was. stan4bart's hook still ends with a setOffset of its post-step
  parametric mean, which replaces the lowered offset with the caller's own.
- Caller: its parametric offset (the BART fit plus the user offset) must rise by S before the next
  transition, or the parametric sampler targets eta lowered by S. Its sampler holds its position and a
  cached log density privately, so it is rebuilt at the moved position, as the ridge move does (one rebuild
  can serve both, but the ridge move rebuilds only when it moved, so the level move must force it). (a_g, u_g)
  and w_g are computed from the current position, not from a stored row, for two reasons: the ridge move
  makes the row stale, and with kept fits the next hook's current row points at a row not yet written. The
  recorded fit subtracts this iteration's BART offset, written after the move, so the stored fit is the pure
  forest. The binary response (the latents) is unchanged.
- n.thin > 1: the hook acts on the first sweep of each n.thin, once per parametric step; so does the move.

Why sampling only is valid: during sampling every kernel is time-homogeneous and pi-invariant with the
move as without it, so the kept draws are a pi-invariant chain started where warmup ended. Warmup's
kernel adapts, its draws are discarded, and the switch from warmup to sampling is fixed by the schedule, not
by the state. Nothing in warmup's adaptation reads the move. Running it in warmup would be equally valid
(warmup is discarded) but the adaptive sampler takes no moved position; leaving it out costs mixing only: the
level enters sampling where warmup left it, and the first sampling iteration redraws it from its orbit
conditional. This note proves invariance only. It does not prove that the composed kernel is irreducible: the
move has no point mass at the identity, so it is not a mixture containing the existing kernel, and nothing
general makes a cycle of an irreducible kernel and an invariant one irreducible. That property is assumed for
the composition, as it is for every move already added to this sampler (the ridge move, the engine's zero-sum
level step); the on/off comparison in the stan4bart test is the empirical check that the chains agree.

**Statuses.** The operation answers DBARTS_INVALID_ARGUMENT, touching nothing and drawing nothing, on a
precision that is negative or not finite or a location that is not finite, checked first; then
DBARTS_UNSUPPORTED, touching nothing and drawing nothing, unless the sampler has one mean forest of constant
or monotone constant leaves, no combiner, no variance forest, and a gaussian
response with normal errors, a probit response or a logistic response, binary or binomial (all fixed at
creation, and the families the invariance here was checked for); then DBARTS_OK with S = 0 and nothing drawn when no tree is eligible; and
DBARTS_INVALID_ARGUMENT, nothing drawn or touched, when Pi or the mean is not finite (a finite precision near
the largest double times rho^2 overflows). An infinite precision would be a point mass at the location, which
holds the current state only at location 0, where the move is the zero-sum step; it is refused rather than
special-cased. A mixture of the move and the identity, chosen by quantities constant on orbits or fixed by
history, keeps pi, which covers the per-tree sit-outs and the zero shift at E empty.

Precision 0 is accepted and is a promise the operation cannot check: the caller has a direction it will move
by -S whose prior is flat along the orbit (a flat-prior intercept, say). Passing 0 with nothing to move would
let the forest rise by S uncompensated, which changes the posterior. So a caller with no block in G (no block
with a level direction: only `(0 + x | g)` blocks, or no random effects) does not call at all; there the
precision (sum over an empty set of 1/omega_g)^-1 is infinite, which the operation would refuse anyway.

The caller's handling of each status: DBARTS_OK with S written, apply step 3 with that S (S = 0, written
without a draw when no tree is eligible, means hold z; step 3 at S = 0 would also be exact);
DBARTS_UNSUPPORTED, no move, hold z, not a failure (a creation property, so the caller may stop calling for
the fit); DBARTS_INVALID_ARGUMENT, the caller's own bug or a factor it could not compute: skip the move for
that iteration, or fail the chain, as the hook does for a non-finite offset.

**No allocation.** The operation allocates nothing, as every view operation must. Its buffers are sized
before the hook can call: the per-tree factors `levelVariance_` and `levelDraw_` by
[`Chain::prepareSharedLevelShift`](../../src/bartcore/chain.hpp), which `Sampler::run` calls on every chain
whenever a sweep hook is set and which runs the accumulation once without drawing or writing; each tree's
bottom-node scratch, reserved before any tree grows; and the monotone leaf's geometry scratch, which the seam
builds for the same leaf set the sweep's own leaf draw built for that tree (its capacity never shrinks).

**Rounding.** totalFits rises by fl(1'c) on each row while the leaves rise by c_t, an additive gap of a few
ulps that rides in totalFits until it is next re-derived, as the zero-sum step's does. The caller lowers its
intercepts by the returned S through z -= d_g w_g, which moves Z b by -S to a few ulps.

## A logistic response

The response is [`LogisticResponse`](../../src/bartcore/model.hpp): binary (y_i in {0, 1}, one trial) or
binomial (y_i successes in n_i whole trials), each row with a whole count q_i (its case weight, 1 when none:
this response's weights are counts, not precisions) and the 0/1 mask. A row is in the likelihood when the mask
keeps it, q_i > 0 and n_i > 0 (`LogisticResponse::isActive`); I is the set of those rows. fitScale is 1 and
fitShift 0, so rho = 1, f_i = sum_t mu_{t, l_t(i)}, and psi_i = f_i + eta_i + o_i is row i's log-odds. Every
amount here is on the log-odds scale, and the caller's units and the engine's coincide. omega_i with a row
index is row i's Polya-Gamma latent; kappa_i below is Polson, Scott and Windle's, not the fit shift.

**The target, with and without the latents.** With b_i = q_i n_i and kappa_i = q_i (y_i - n_i / 2)
(`LogisticResponse::kappa`), row i in I contributes lik_i(psi_i) = exp(q_i y_i psi_i) / (1 + exp(psi_i))^(b_i),
whose log is q_i log dbinom(y_i, n_i, plogis(psi_i)) less a constant. Polson, Scott and Windle (2013),
Theorem 1: for b > 0 and every real a, (e^psi)^a / (1 + e^psi)^b = 2^-b e^(kappa psi) int_0^inf
e^(-omega psi^2 / 2) p(omega) d omega, p the PG(b, 0) density and kappa = a - b/2, and the integrand normalized
in omega is the PG(b, psi) density. With a = q_i y_i and b = b_i, lik_i is the omega_i-marginal of

    l_i(psi_i, omega_i) = 2^(-b_i) exp(kappa_i psi_i - omega_i psi_i^2 / 2) PG(omega_i; b_i, 0),

and omega_i given psi_i is PG(b_i, psi_i). The augmented target pi(x, omega) is the target above with l_i in
place of lik_i for each i in I, on x times (0, inf)^I; its omega-marginal pi(x) is the target with the binomial
lik_i. A row outside I has no latent coordinate: the value the code keeps there is a cache that enters no term,
since the tree statistics weight it by 0 (`workingWeights` serves the mask times omega while any row is out).

**What the trees read.** `LogisticResponse::refreshLatents` draws, for each row in I, omega_i as the sum of
b_i independent PG(1, psi_i) draws at psi_i = totalFits_i + offset_i. That is PG(b_i, psi_i) exactly for whole
b_i: by Polson, Scott and Windle's Definition 1, PG(b, c) is (1 / (2 pi^2)) sum_k g_k / ((k - 1/2)^2 + c^2 /
(4 pi^2)) with independent g_k ~ Ga(b, 1), and b independent Ga(1, 1) sum to Ga(b, 1) term by term. It then
writes the working response y^w_i = kappa_i / omega_i - o^e_i, o^e the engine's offset in force, and the trees
backfit against y^w under precisions omega_i with sigma held at 1. Since

    -omega_i (y^w_i - F_i)^2 / 2 = kappa_i psi_i - omega_i psi_i^2 / 2 - kappa_i^2 / (2 omega_i)

whenever y^w_i = kappa_i / omega_i - o^e_i and psi_i = F_i + o^e_i (F = totalFits), the trees' conditional given
omega is pi(x, omega)'s, provided y^w matches the offset in force. That is the class's invariant: every setter
that changes an input of y^w (`setResponse`, `setWeights`, `setBinomialCounts`, `setOffset`, `restoreLatents`)
rebuilds it from the held omega on every row and draws nothing.

**The move with omega held.** The group acts on (mu, z) as above and fixes omega with every other
coordinate; on each tree configuration's component it is still x -> x + B(u)(c, d) with unit Jacobian, so Liu
and Sabatti's Theorem 1 applies to pi(x, omega) as to pi(x). psi_i is unchanged on every row under every gamma
("The fit moves by exactly S" reads only the routing and the level directions), each l_i reads (x, omega) only
through (psi_i, omega_i), and omega is held, so every l_i is constant along the orbit and p_x(c, d) is the
product of the leaf prior and the N(0, I) term of z computed above, with rho = 1: the same for every omega,
response, count, trial count and mask. The engine draws it unchanged; the draw reads no latent, response or
weight. Two consequences:

- (J) The move, holding omega, leaves pi(x, omega) invariant. After it omega is still a draw from
  pi(omega | x') = prod_i PG(b_i, psi_i), since psi is unchanged: the held latents need no redraw.
- (M) The move's transition on x does not depend on omega and leaves the marginal pi(x) invariant: if
  (x, omega) ~ pi then (x', omega) ~ pi by (J), so x' ~ pi(x). This is the form a caller that steps its own
  part on the marginal likelihood needs.

**Position in the sweep.** Each sweep, `Chain::runSweeps` runs the hook; then the collapsed rescaling move
where it applies, which reads no latent; then `Chain::drawAugmentation`, which draws omega at totalFits plus the
offset in force; then the trees, leaves and k. dbarts.h states the latents' part of this order as a contract
(`dbarts_sampler_getLatents`). If kernels K_1, ..., K_m each have a transition on x that does not depend on
omega and each leaves pi(x) invariant, then K_1 ... K_m followed by omega' ~ pi(omega | x') leaves pi(x, omega)
invariant: under pi, x ~ pi(x); the K_j ignore omega, so x' ~ pi(x); then (x', omega') ~ pi. So the move may sit
anywhere in the hook: by (J) beside a caller step that keeps pi(x, omega), by (M) beside a caller step on the
marginal (such as one on the exact binomial likelihood), with the collapsed rescaling move and the latent draw
following. A caller whose own step reads omega has it only from a draw callback's latents, which fire on recorded
sweeps; those are the chain's current latents only when the sweep before the hook was recorded, and a step given
older ones is not exact. That is a rule for the caller's step; the move moves no psi and redraws no omega. A
cancel inside the latent draw after the move leaves some rows with this sweep's draw and the rest with the held
latents, which (J) and the rows' conditional independence make a valid state.

**The working response after the move.** On done, the operation writes o^e_i - S into the per-chain offset
buffer and installs it with the transform held; `LogisticResponse::setOffset` rebuilds
y^w_i = kappa_i / omega_i - (o^e_i - S) on every row at the held omega and draws nothing. F rises by the applied sum and, at rho = 1, the
offset falls by the same number, so psi_i and y^w_i - F_i are unchanged on every row to rounding. Under the
order above the latent draw rewrites y^w on every row in I before any tree reads it, so this sweep's trees do
not read the move's rebuild; it is what the chain holds between the move and that draw, on rows outside I
after it, and between runs when a hook stops the run after the move, where a prior draw of the trees reads it.
The rebuild is required by the invariant and by any reader a later order admits, not by this sweep's draws: an
operation that skipped it would move no draw under the current order, so only a direct test of y^w sees it.

**Rows out, counts, trials, the monotone leaf.** A leaf whose rows are all outside I (masked, of count 0 or of
zero trials) is occupied, since occupancy counts every routed row; it is a coordinate with its prior factor and
no likelihood factor, and it moves. An empty leaf stays at 0; a stale tree, and a monotone tree with an empty
leaf, sit out, as above. The monotone sds read the geometry, k and the leaf scale, never sigma or omega. Counts
and trials must be whole for the latent draw to be exact; that is the response's own premise, with or without
the move.

**The caller's factor** is on the log-odds scale and, at rho = 1, handed over as is: its prior's factor along
its level directions exactly as above. Its likelihood term, marginal or augmented, does not enter, since psi is
unchanged.

**What the predicate reads.** [`Chain::sharedLevelShiftApplies`](../../src/bartcore/chain.hpp) admits the
logistic family beside probit and gaussian with normal errors. A multinomial chain carries the logistic family
too (its family marks the binary families' fixed sigma), so only the combiner and forest-count checks refuse it.
The ordinal, negative binomial, AFT and Student-t responses each rebuild a working response from latents of
their own that this note does not derive, and stay refused.

**Published or ours.** The augmentation and the conditional of its latents are Polson, Scott and Windle's (2013,
Theorem 1 and Definition 1); the generalized Gibbs step is Liu and Sabatti's; the lemma is elementary. Ours: the
level group applied on the augmented space with the latents held, and the claim that rebuilding the working
response at the held latents is what keeps the trees on that space's conditional after the move.

## The exact tests

Three: two in dbarts against a closed form, which carry the engine half, and one in stan4bart, which carries
the caller's half; each with mutants that must fail. (a) and (b) play the caller with test code, so without
(c) an error in stan4bart's w_g, omega_g, a_g, step-3 split, z update, offset update or rebuild would change
the posterior and no test would see it.

**(a) Orbit only, in tests/cpp** (`runLevelShiftTests`, the `level` suite). A chain with frozen trees and fixed
k, the caller played by the test code (two blocks, one an intercept with a correlated slope over five levels,
one a scalar intercept over four, in the non-centered chart), no sweeps: call the operation N = 4 x 10^4
times, the test applying step 3 after each. The move draws the whole orbit's conditional, and that
conditional is the same distribution of points from every point of the orbit, so the cumulative (c, d) after
each call are iid draws from the Gaussian pi restricted to the orbit through the start. The reference is
computed independently of the factorization: with the joint's precision Lambda over (mu, z) (a Gaussian
linear model given the frozen structures), the orbit's covariance is (E' Lambda E)^-1 and its mean
-(E' Lambda E)^-1 E' Lambda x0, E the orbit's basis and x0 the start (the likelihood's linear term drops,
since the design annihilates E, which the test asserts). The reference's per-leaf sds come from the model's
definition (the leaf scale, the blocks() factors, k and, for the monotone leaf, the inflation applied to the
leaves the test knows to be constrained), not from the seam. Tolerance: iid draws, so each quantity's mean
has standard error sd / sqrt(N) and its variance ratio sd sqrt(2 / (N - 1)); bounds of 5 give a false failure
of about 6e-7 per quantity at any seed, and at N = 4 x 10^4 the variance bound is 0.035. Fixtures: a gaussian
response with range not 1, a user offset, weights with a leaf of zero-weight rows only, a leaf of masked rows
only (both move), blocks() factors, a stranded empty leaf (stays 0) and a stale tree (does not move); a probit
response; a monotone forest with and without an empty leaf; and three logistic responses, after a burn-in that
leaves real Polya-Gamma draws in omega: binary with whole counts (one leaf's rows all of count 0), the mask (a
leaf of masked rows only), blocks(), an empty leaf and a stale tree; binomial, with trials (one row of none) and
counts; and a monotone forest with no empty leaf. Each call also checks S against rho times the applied sum,
totalFits moved by S / rho on every row, the working response less totalFits unchanged, and the offset the
chain borrows; on a logistic response, too, the latents bitwise unchanged, the working response equal on every
row to kappa / omega less the offset in force, kappa formed by the test from y, the counts and the trials, to 4
ulps (a probit-style rebuild, latent less offset, passes the gap check and fails this one), and totalFits plus
the offset and the log-likelihood unchanged to 1e-12 relative. The joint precision's likelihood weights are the
precisions the trees read, so on a logistic response the reference is the joint given the held latents. The
caches match the leaves after the calls and a sweep follows. The same suite holds precision 0 against the
forest's own N(M, V), every status through the flat C API's view (the generator's state compared; a logistic
sampler moves, and a negative binomial, an ordinal, an AFT and a multinomial sampler are refused), and a hooked
run of four chains bitwise equal at one and two threads. tests/cpp's allocation counter holds every call at zero
allocations over hooked runs of 200 sweeps on a constant and a monotone forest and on a logistic sampler, from a
fresh sampler of one chain and of two, after a state install, and after a prior draw of every tree under a
structure-freezing mixture (the trees sit out the first call and are eligible at the second).

**(b) End to end, through the C API consumer** (benchmarks/R/level-shift-exact.R, an exact gate). A frozen-structure forest, gaussian, sigma and k fixed, a caller compiled against the
installed header with a random intercept and slope at fixed Sigma (so the slope-adjusted location is
exercised end to end) drawing its effects from their Gaussian conditional given the forest's fit, and the
move in the sweep hook. With the leaves in original units, mu^o = rho mu, the posterior of (mu^o, b) is
Gaussian: with D = [A, Z] (A the occupied-leaf indicators), W the weights,

    Lambda = D' W D / sigma^2 + blockdiag(1 / (rho s_tl)^2 over leaves, Sigma^-1 per level),
    mean   = Lambda^-1 D' W (y - o - kappa) / sigma^2

Compared: the forest's fit at one row and each intercept, means and sds, within 5 batch-means standard
errors over 20 batches. Without the move the same chain is still exact but mixes slower along the level,
which is why (a) carries the power and (b) the composition; the run stops if any call after the first
returns S = 0, so a move that never runs fails. The caller holds its effects on odd sweeps, an identity
step, so one that does not lower its intercepts by S writes an offset the move did not leave and fails too.
(b) cannot see the split across trees, which the zero-sum step redraws; (a) carries it.

The gate's logistic arms run the same composition on a binomial logistic sampler: 36 rows with trials, whole
counts, a user offset and three rows out of the likelihood (count 0, zero trials, masked) that alone fill one
leaf; two trees drawn from the prior until that leaf exists and at most five leaves are occupied, then frozen;
k fixed, so the collapsed rescaling does not run. The caller holds three random intercepts at a fixed prior sd
and either steps them by random-walk Metropolis under the exact binomial likelihood (`logistic`) or draws them
from their Gaussian conditional given the latents the draw callback delivers (`logistic-latent`). The target,
with the latents integrated out, is not Gaussian; the reference is importance sampling over the occupied leaves
and the intercepts from a t_5 at the mode, covariance 1.44 H^-1, 4 x 10^5 points, stopping if the effective
size falls below 10^5, its own standard errors joined to the chain's in each z. The caller sees the forest's
fit, not its leaves, so the arms compare each occupied cell's fit (the cell of the rows out of the likelihood
among them), each intercept and the intercepts' sum, means and sds, at the same bound. The arms fail on a
factor of 0 and on a move that does not lower the chain's offset, and stop on a move that refuses. The user
offset is centered at 3, where the latents' mean moves with the log-odds. There `logistic` fails a chain that
draws the latents after the trees, which leaves the trees conditioned on latents gone stale at the caller's step:
13 to 18 standard errors out over six seeds, against 2.5 to 4 over three at a center of 0. In `logistic-latent` that order
is valid, every step conditioning on the current latents, and the arm passes it. The logistic arms run full-size
batches in quick mode too, since at a tenth of the size the error reads 3.7 to 8 standard errors out, not
reliably past the bound; (a) does not see it.

test-capi.R's compiled consumer adds the operation from a hook: the statuses and S against the trees' fit on a
gaussian, a probit and a logistic sampler, and a hook that never calls it leaving the draws bitwise those of an
unhooked run.

**(c) The caller's half, in stan4bart.** Three parts, not built here.
- Orbit test of the caller's log density, exact, no sampling: a design with an intercept-and-slope block
  (and one with p = 3, to cover the onion construction of T) plus a second, scalar block, at a fixed
  position. Evaluate the log density at the moves the caller would make for a set of shifts, with its
  offset raised by the shift and z lowered by d_g w_g using its own w_g. Per block, moving that block alone
  by d: log p(d) - log p(0) must equal -omega_g d^2 / 2 + omega_g a_g d to rounding (a quadratic exactly, so
  three points fix it and a fourth checks it), recovering the caller's omega_g and a_g; the linear predictor
  must not move. Then the caller's (omega_h, A) must equal (sum 1/omega_g)^-1 and sum a_g, and moving all
  blocks by its step-3 split of a given S must give a log density whose change matches the product of the
  per-block Gaussians at that split.
- Rebuild check: after a move, the parametric sampler's position and cached log density equal the moved
  position's.
- On/off comparison: posterior means and sds of the fixed effects, the group sd, the group effects' common
  part, sigma and fitted values with the move on and off, on a high-noise design where the chain without
  the move already mixes, within Monte Carlo error. This is also the empirical check on the composed chain's
  ergodicity (Composition, above).

## Cases a user can reach

| Case | Reached by | The operation or the caller |
|---|---|---|
| Linear or gp leaves | stan4bart's bart_args = list(leaf.prior = linear(columns = ...)) or gp(...); any dbarts sampler built with those leaves | UNSUPPORTED, nothing drawn; the caller holds z and treats it as "no move", not a failure |
| A combiner (multinomial, BCF, sharers) or several mean forests | dbarts samplers | UNSUPPORTED |
| A variance forest, any family but gaussian with normal errors, probit or logistic | dbarts samplers | UNSUPPORTED |
| A logistic response, binary or binomial, with counts and the mask | dbarts samplers; stan4bart's binomial logit fits (0/1 weights, no counts) | accepted: "A logistic response" |
| A logistic response with the collapsed rescaling move on | dbarts' logistic samplers with k drawn | covered: the move runs in the hook, the rescaling move after it reads no latent, the latent draw follows |
| Ordinal, negative binomial, AFT and Student-t responses | dbarts samplers | UNSUPPORTED: each rebuilds its working response from latents of its own, not derived here |
| Counts or trials not whole on a logistic response | a caller that skips the response's integrality check | outside the response's own premise: the latent draw is not exact there, with or without the move |
| Monotone forest | stan4bart's bart(monotone()) | derived above: trees with an empty leaf sit out |
| A stale tree | the sweep after a prior draw or reset | that tree sits out; none eligible: S = 0, no draw |
| k infinite, or a zero leaf sd | k = Inf | the tree sits out; S = 0 if none remains |
| precision 0 | a caller with a flat factor | accepted; a promise that the caller still moves a direction by -S |
| No block with a level direction (only `(0 + x \| g)` blocks, or no random effects) | stan4bart | the caller does not call |
| precision < 0 or not finite; location not finite; a factor that overflows once converted | misuse | INVALID_ARGUMENT, nothing touched |
| A hook that shifts and writes no offset | any hook | exact: the operation lowered the chain's offset itself |
| A user offset with offset_type other than "default" | stan4bart | the caller does not call: "bart", "ranef" and "parametric" break invariance, and "fixef" feeds the two blocks different likelihoods, so there is no joint target to keep. With no user offset every type is the default joint, so the rule keys on "no offset, or type default" |
| A block with no level direction, `(0 + x \| g)` | stan4bart | sits out (d_g = 0) |
| A level direction with no intercept column, `(0 + f \| g)` | stan4bart | the caller may include it with v_g = 1 or skip it; both exact |
| Non-Gaussian group effects, or a level held by a t or Laplace prior | no stan4bart prior today | the caller must not call |
| Warmup | stan4bart | not called |
| An R loop around a dbarts sampler | dbarts | no R method: the operation is C only |

## Calls, each with its alternative

1. Shape: a chain-view operation, scalar per call. Alternative: a DBARTS_C_API_LIST entry with per-chain
   arrays, which cannot be called inside a run, where stan4bart's parametric step lives.
2. The offset after a shift: the operation lowers the chain's own offset by S, an O(n) pass into the
   per-chain buffer `setOffset` writes, so the call alone keeps fit plus offset. Alternatives: a per-chain
   flag with the engine failing the run when a hook returns with a shift after its last offset write, which
   has no way to say why the run stopped; or the contract alone, where such a hook leaves the engine's
   likelihood off by S, silently.
3. The split across trees: step 2's random split (the largest block, |E| + 1 normals). Alternatives: the
   fixed split S v / V (one normal); the uniform split (a smaller block).
4. The returned shift is the applied sum rho fl(1'c). Alternative: the drawn rho S_int, leaving a rounding
   gap between the two sides.
5. Stale trees sit out one by one, as in the zero-sum step. Alternative: refuse the call whenever any tree is
   stale (also exact, decided by history).
6. The monotone leaf is accepted with the sit-out rule. Alternatives: refuse it, or move every leaf of a
   monotone tree, empty ones included.
7. Infinite precision is refused. Alternative: reproduce the zero-sum step.
8. Accepted only where invariance was checked, gaussian with normal errors, probit and logistic, one mean
   forest, no variance forest, the residual held in either precision (single joined the fixture on 2026-12-20,
   dec-B984). Alternative: every family a hook reaches, each added to (a)'s fixture.
9. The monotone sds come through a per-tree seam that calls back once per leaf with its sd, so the operation
   keeps its sds in the factors it already holds. Alternative: an array of sds, a further buffer to size
   before the run.
10. The engine checks Pi and the mean once, after the trees are known; no tree eligible answers S = 0 before
    that check (Pi is not defined without V). Alternative: a separate check on the converted factor before
    the trees, which cannot catch an overflow in Pi's sum and duplicates the later check.
11. The warm pass runs inside `Sampler::run` whenever a sweep hook is set, so the engine owns the
    no-allocation guarantee. Alternative: a sampler operation the bridge's run entry calls after preparing
    the hook, one more facade virtual every caller of `run` with a hook must remember.
12. A logistic response is accepted binary and binomial alike, with counts and the mask: the derivation has no
    case on b_i = q_i n_i. Alternative: binary only, which leaves the move off for other dbarts callers for no
    reason the derivation finds.
13. tests/cpp pins a logistic working response directly, as kappa / omega less the offset in force, formed by
    the test: under the current sweep order no distributional gate sees a skipped or probit-style rebuild.
    Alternative: the gap check alone (working response less totalFits), which catches a skipped rebuild and
    not a probit-style one.
14. tests/cpp pins the latents bitwise across each call: the operation draws only the move's normals.
    Alternative: leave them unpinned, since a redraw from PG(b_i, psi_i) would still be exact.
15. dbarts.h states the scale as the probit latent's or the log-odds for a logistic response. Alternative: "the
    linear predictor's, for a binary response", one phrase for both links.
