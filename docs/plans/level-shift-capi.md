# level-shift-capi: the engine draws the level a forest shares with the group intercepts around it

Status: all four slices landed. S1 on dbarts main (e5843015f to cd4317701, rebased on 71b7a2fa0; dec-A532). S2, S3 and S4 on stan4bart main (6133c33 to 6cdbe50, pull request 22): S2 the move (69d1433; review fixes 0ffdb95, 6d566a1, 16bd468, 46a4f06, a27a4f7; dec-A555), S3 `0 + f` fit as `f` (44c22ed, 7063e62, 5dfb709, 6cdbe50; dec-B912, dec-A556), S4 the mixing bar (fe34acd, ccc27d4; dec-A557): the three primary cells 0 of 100 over R-hat 1.01 on, no scope cell worse on, the slopes cell at noise 0.02 over the bar but not worse, the move's limit. Ruled 2026-12-08, dec-B891 ("(a) is fine."): one dbarts.h
entry, added before 1.0-0. Everything else here is a call ([Calls](#calls)), including the orchestrator's calls
recorded with the ruling (on by default with an off switch, C-only, sampling not warmup, an exact test against a
closed form), which this plan keeps with reasons. It revises one of the proof's calls, its call 2 (call C2 here).

agent: one opus implementer per repository line (dbarts S1, stan4bart S2), effort high; one opus reviewer who
runs mutants on S1 and S2; a sonnet implementer and reviewer for S3 and S4.
rng: NEUTRAL for dbarts: no existing path calls the new operation, and the zero-sum level step keeps its stream,
so no baseline in benchmarks/baselines/MANIFEST, no snapshot and no exact gate moves. SHIFTING for stan4bart
fits with a random-effect block that has a level direction, in the sampling phase only: their seeded draws move,
their posterior does not. S3 changes what a `0 + f` fit reports (call C16, the maintainer's); stan4bart's
posterior baseline is re-recorded ([Draws: RNG class and baselines](#draws-rng-class-and-baselines)).
window: before 1.0-0 (dec-B891), after threaded-chains S3 (stan4bart 2295f0e, landed 2026-12-11).
budget: dbarts ~240 lines of package code (header text included), ~740 of tests; stan4bart ~325 package, ~390
tests. Forecast and stop rule under [Slices and sizes](#slices-and-sizes).

## Goal

A stan4bart fit with random intercepts mixes along the level its forest shares with its intercepts. Once per
iteration of the sampling phase, stan4bart hands each chain's engine two numbers from its intercepts' prior; the
engine draws the shared shift exactly, moves its occupied leaves, training fits and that chain's offset, and
returns the shift, which stan4bart takes off its intercepts. The posterior is unchanged; the intercepts' mean,
the forest's level and the common part of `ranef` get usable Monte Carlo error.

## Context

- The defect: on a 20-group design (n 500, 4 chains x 4000 kept) the intercepts' mean had R-hat above 1.01 in
  100, 98 and 13 of 100 fits at noise sd 0.02, 0.1 and 0.5 (the level diagnosis, dbarts
  scratch/s4b-level-diag/report.md, classic unsplit R-hat, with the zero start of stan4bart 34b45bb). stan4bart's
  docs/plans/re-scale-mixing.md, "The shared level does not mix, at any skip", records lag-1 0.97 to 0.99 on every
  design at every skip. dbarts 0.9-34's `rbart_vi` mixed the same way (the MCMC memo ran it: lag-1 0.994 and
  0.998).
- The proof: dbarts scratch/level-proof/proof.md, revision 2, refereed by two independent referees (reports
  scratch/agent-reports/a7fe9ad007da42d4d.md and a3f3889fa3385a7cf.md; neither found an error in the move). It
  proves the move a generalized Gibbs step on a translation group (Liu and Sabatti 2000, Theorem 1) acting on the
  occupied leaves and stan4bart's standardized effects at once, derives stan4bart's two numbers, and states the
  engine spec, the exact tests owed, the cases it does not cover and its calls 1 to 7. S1 moves it to
  docs/design/level-shift-capi.md, revised to the shape built here (call C2 changes its call 2). This plan
  restates none of its algebra.
- Design memos: dbarts scratch/level-move-design/memo-cpp.md (interface and ownership), memo-mcmc.md (sampling
  options, the bar), papers.md (Yu and Meng 2011, Spanbauer and Sparapani 2021, Liu and Sabatti 2000).
- The engine already takes two moves of this kind: [`Chain::drawLevelShift`](../../src/bartcore/chain.hpp), the
  zero-sum step across trees (the slice S = 0 of this move), and
  [`MultinomialForestCombiner::afterCombine`](../../src/bartcore/combiner.hpp), a dataset-wide shift from the leaf
  prior alone. The cache rule an additive leaf move follows is
  [`ForestCombiner::afterCombine`](../../src/bartcore/combiner.hpp)'s, checked by
  [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp).
- The hook it runs in: threaded-chains ([Per-chain values on a copy (ruled)](threaded-chains.md#per-chain-values-on-a-copy-ruled)).
  stan4bart's `stepParametric` (src/init.cpp) is the sweep hook; it runs the whole parametric step inside one
  `dbarts_sampler_run` per chunk and talks to its chain only through the view
  ([`DBARTS_CHAIN_VIEW_OPS`](../../inst/include/dbarts/dbarts.h), implemented by
  [`chainViewSetOffset`](../../src/bridge_core.hpp) and
  [`shippedSweepTrampoline`](../../src/bridge_core.hpp)).
- dec-B902 (ruled 2026-12-10, "Let's do your revised recommendation."): every flat C API entry that takes a
  sampler returns a status; during a run, reads of facts fixed for the run succeed and every other entry returns
  the invalid-argument status and changes nothing; the deferred R error raised after the join is retired. Built
  under board item capi-sampler-info, not here.

## What a stan4bart user gets

- The intercepts' mean, the forest's level and every quantity that splits the level between them (the common
  part of `ranef`, `bart_train`, a prediction's forest part) mix in the sampling phase. The posterior, and so every
  summary in expectation, is unchanged; seeded draws of a fit with such a block change (call C12).
- Which fits: any fit with a random-effect block whose design holds a constant, `(1 | g)`, `(1 + x | g)`,
  `(0 + f | g)` on a factor `f`, on a continuous or binary response, unless a user offset replaces the
  forest (`offset_type = "bart"`) or the random effects ("ranef", "parametric"). A block like `(0 + x | g)` sits out; a fit with only such blocks, or none, draws
  exactly as before. Linear and gp leaves (`bart_args = list(leaf.prior = linear(...))`) get no move: the engine
  answers unsupported and the fit runs as today. A step whose numbers are not finite (a group sd near 0) skips the
  move for that iteration and the fit goes on.
- On by default, turned off with `options(stan4bart.level_move = FALSE)`, as the scale's ridge move is turned off
  with `options(stan4bart.ridge_move = FALSE)` (stan4bart's own precedent: an option, not a formal argument, since
  it is a switch for measuring what the move buys and changes no estimate; base R keeps such switches in
  `options()` too). The help's paragraph on `stan4bart.ridge_move` gains a sentence. For the maintainer: call C12.
- Cost: one O(leaves + n) pass per chain per iteration in the engine and an O(q) step in stan4bart; the frozen
  sampler's rebuild is shared with the ridge move's when both run. S4 records the wall time per fit, on and off,
  from the bar's own fits; no bar, a slowdown above 5 percent reported.
- S3 (call C16, the maintainer's, ruled (a)): a fixed-effect design that loses a rank to stan4bart's centering, the
  common case being `0 + f`, gets one answer under both `QR` settings. Today the call runs with `QR = FALSE` (three
  coefficients for a three-level `f`, their common level held only by their prior) and stops in `qr.solve` with
  "singular matrix 'a' in solve" under `QR = TRUE`; stan4bart 0.0-13.1 did the same (see
  [Fixed effects with a rank lost to centering](#fixed-effects-with-a-rank-lost-to-centering)).

## Design

### The entry (dbarts.h)

One operation appended to the chain view, so one new last member of `dbarts_chain_view`:

    #define DBARTS_CHAIN_VIEW_OPS(X) \
      X(int, setOffset, (dbarts_chain_view* view, const double* offset)) \
      X(int, setSigma, (dbarts_chain_view* view, double sigma)) \
      X(int, drawSharedLevelShift, (dbarts_chain_view* view, \
                                    double precision, double location, \
                                    double* shift))

Its header text, in the view's own block (the contract the builder writes; wording may tighten):

    drawSharedLevelShift draws, from this chain's generator, the level the
    forest shares with a Gaussian level the caller holds, and moves the forest
    by it. precision and location are the caller's Gaussian factor on the
    amount S its own level falls by, on the original response scale (the
    latent's, for a binary response), computed from the caller's state at the
    call, along exactly the levels it will lower by S; precision 0 is a flat
    factor on such a level. A caller with no level to lower must not call:
    the forest would rise by S with nothing to compensate it. On DBARTS_OK
    the chain has added S to the forest's fit on every training row, lowered
    its offset by S, so that fit plus offset is unchanged on every row, and
    written S to *shift; the caller then lowers its own level by exactly S
    before it next conditions on the forest. The lowered offset is the
    chain's own, as after setOffset, until the hook writes it again or a
    sampler-wide offset replaces it. S is 0, with nothing drawn, when no tree
    can move this sweep. DBARTS_UNSUPPORTED, nothing drawn or touched, unless
    the sampler has one mean forest of constant or monotone constant leaves,
    no combiner, no variance forest, double residual storage, and a gaussian
    response with normal errors or a probit response: properties fixed at
    creation. DBARTS_INVALID_ARGUMENT, nothing drawn or touched, on a
    precision negative or not finite, a location not finite, or a factor
    that is not finite once converted to the forest's internal scale.

- Statuses: the three of [`DBARTS_STATUS_LIST`](../../inst/include/dbarts/dbarts.h) as they stand; no new code.
- ABI note. Before 1.0-0: the member appends after `setSigma`, under the view's "1.0-0 field boundary" comment,
  which moves to after it (the initial set is still open); `structSize` grows by one pointer; the operation's
  stringized signature and the struct layout are folded into the token, so
  [`DBARTS_C_API_HASH`](../../inst/include/dbarts/dbarts.h) is re-baked; [`DBARTS_CHAIN_VIEW_FIELDS`](../../src/C_interface.cpp)
  follows from the list with no edit; the version constants do not move; DBARTS_C_API_LIST is untouched, so no
  stub, registration or `R_GetCCallable` name is added. A consumer built against the old header runs unchanged (it
  never reads the member). A consumer built against the new header on a library without it reads past the view's
  `structSize`, so stan4bart guards with `DBARTS_HAS_FIELD(dbarts_chain_view, view, drawSharedLevelShift)` and
  treats absence as unsupported, the header's documented route; S2's run test fails where the move silently does
  not run. After 1.0-0 the same append would be a minor bump.
  Only stan4bart registers a sweep hook among the consumers we maintain; it rebuilds in lockstep.

### How it fits dec-B902

dec-B902's rule governs "every flat C API entry that takes a sampler": the DBARTS_C_API_LIST entries, refused
during a run except reads of facts fixed for the run. This operation is not one. It is a member of the view the
library fills for one hook call, takes the view and not the sampler, reaches that chain alone, and cannot be called
outside a run because no view exists outside one; the header already says what a hook may change it changes
through its chain view. The ruling's reasons point the same way: its precedents (SQLite refusing calls on a
connection from inside its own callback, reader-writer locks refusing writes under a read) are about mutating
shared state under iteration, and the operation writes only state its chain owns on the thread running it (its
leaves, its training fits, its per-chain offset buffer, its generator), never the shared saved-tree store, the
sampler-wide offset or another chain, which is the reason `setOffset` and `setSigma` are view operations. It
returns a status and its value by output argument, as dec-B902 asks of entries. And call C2 makes the operation
complete on the engine's side, so no misuse check needs the deferred error dec-B902 retires. The proof's call 1
(a view operation) is therefore consistent with dec-B902's wording and its reasons; the alternative it rejects, a
DBARTS_C_API_LIST entry taking every chain's values, is exactly what dec-B902 refuses inside a run, where
stan4bart's parametric step lives.

### Engine (S1), by symbol

- [`Chain::drawLevelShift`](../../src/bartcore/chain.hpp): its per-tree accumulation (eligibility, P_t, m_t into
  `levelVariance_` and `levelDraw_`) moves into one private helper both moves call. The zero-sum step keeps its
  arithmetic, its `!(sd > 0.0)` predicate and its draw order exactly, so its stream does not move (tests/cpp's
  existing level tests and verify-anchors pin it). The helper does not carry the zero-sum step's "fewer than two
  trees" exits, which belong to that step.
- The helper reads a tree's leaf prior sds through one per-tree seam beside
  retired: [`priorSdForLeaf`](../../src/bartcore/model.hpp) (gone at the build: the seam left it no caller),
  `priorSdsForTree(tree, bottoms, k, sdOut)` (built as a per-leaf visitor, no sdOut): the constant leaf
  writes its one sd per leaf; [`MonotoneConstantGaussianLeaf`](../../src/bartcore/model.hpp) builds its geometry
  once per tree into `scratch.geometry` and reads each leaf's constrained verdict with
  [`monotoneBoundsFromGeometry`](../../src/bartcore/model.hpp), as its `drawParametersForTree` does, instead of
  `monotoneNeighborBounds`' per-leaf copy into `MonotoneNeighborScratch::leaves` and rebuild. The sds are the same
  values (the verdict is a function of the structure), so the zero-sum step's stream holds, and the per-tree cost
  drops from O(L^2) to the geometry build.
- [`ChainView`](../../src/bartcore/chain.hpp) gains a pure virtual, `drawSharedLevelShift(double precision, double
  location, double* offsetBuffer, double* shift)`, returning an engine outcome (done, unsupported or invalid; the
  bridge maps it). Its class comment, which says its operations never draw from the generator and that a write
  between two runs has the same effect, is revised: this operation draws, and it exists only inside a run. The
  `Chain` override, all on internal units with rho = `ResponseModel::fitScale` ([`ResponseModel`](../../src/bartcore/model.hpp)):
  1. unsupported unless the leaf is constant (`leafIsConstant`), no combiner is installed, there is one forest, no
     variance forest (`hasVarianceForest` false), `ResidT` is double, and the response is a `GaussianResponse` or
     a `ProbitResponse` (a flag set where the constructor picks the response model; `TResponse`, the logistic,
     AFT, ordinal and negative binomial models answer unsupported, call C10); nothing touched;
  2. Pi = 1/V + rho^2 precision and the mean (M/V + rho precision location)/Pi computed after the helper; either
     not finite: invalid, nothing drawn or touched (a finite precision near DBL_MAX times rho^2 overflows);
  3. the helper over forest 0: a tree sits out when its leaf map is stale, a leaf's prior sd fails
     `!(sd > 0.0)`, or (monotone) it has an empty leaf; no tree eligible: `*shift = 0`, done, no draw;
  4. one normal for S_int from N(mean, 1/Pi), then one per eligible tree in tree order for the split
     c = X - v (1'X - S_int)/V (call C3);
  5. adds c_t to every occupied leaf of tree t ([`Tree::leafIsEmpty`](../../src/bartcore/tree.hpp) false), sums
     the applied c_t in tree order into s, adds s to `totalFits` on every training row, writes `*shift = rho s`
     (call C4);
  6. writes `offsetBuffer[i] = offset[i] - *shift` (offset from `ResponseModel::offset`, 0 where it is null; in
     place when the chain already borrows that buffer) and installs it as
     [`ChainView::setOffsetHoldingScale`](../../src/bartcore/chain.hpp) does (call C2).
  Test fits, the k statistic, node statistics and saved trees are not touched: the sweep rewrites or re-derives
  each before any reader (the proof's Composition section lists each). The latents are drawn after the hook from
  `totalFits` plus the offset, which the move leaves fixed.
- No allocation inside the operation (call C8). It relies on four buffers, each sized before the hook can call:
  `levelVariance_` and `levelDraw_`, reserved to the tree count by an engine `prepareSharedLevelShift()` that the
  run's hook preparation calls per chain on the main thread; each tree's `bottomScratch`, reserved to nodes + 2 by
  [`reserveForMove`](../../src/bartcore/chain.hpp) before any tree grows; and the monotone leaf's
  `scratch.geometry`, which the per-tree seam builds for the same leaf set the sweep's own
  `drawParametersForTree` built for that tree earlier in the sweep (capacity never shrinks). The seam never
  touches `MonotoneNeighborScratch::leaves`, the vector a stale tree's first eligible call would otherwise grow
  after `sampleTreesFromPrior` under a frozen structural mixture. The warm pass runs the helper once without
  drawing or writing, so a run's first hook call meets warm buffers too. One SamplerBase virtual forwards it:
  `--preclean` after the facade change.
- A variance forest, fp32 residual storage and every family but gaussian (normal errors) and probit answer
  unsupported (call C10): the proof checks only those two, and widening the set later changes no signature.

### Bridge (S1)

- `chainViewDrawSharedLevelShift` beside [`chainViewSetOffset`](../../src/bridge_core.hpp):
  refuses a precision negative or not finite and a location not finite with DBARTS_INVALID_ARGUMENT before
  touching anything (call C7: infinite precision is refused), then calls the chain with
  [`ChainViewTarget`](../../src/bridge_core.hpp)'s `offset` buffer, the one `setOffset` already
  writes, allocated at registration; maps the outcome (unsupported to DBARTS_UNSUPPORTED, invalid to
  DBARTS_INVALID_ARGUMENT); writes `*shift` only on DBARTS_OK.
- [`shippedSweepTrampoline`](../../src/bridge_core.hpp) fills `view.drawSharedLevelShift`;
  [`ShippedSweepHook::prepareRun`](../../src/bridge_core.hpp)'s caller runs the warm pass above.
- The header text and the token, as above. docs: the design note (the proof, moved and revised), a sentence in
  [Callbacks and errors](../architecture.md#callbacks-and-errors), a row in
  [5. The sweep-boundary hooks that exist](../design/bart-as-a-component.md#5-the-sweep-boundary-hooks-that-exist),
  and the NEWS entry for the flat C API gains the operation if it lists the view's operations.

### stan4bart (S2), by symbol (another repository: prose)

- R, `stan4bart_fit.R`: read `stan4bart.level_move` beside `stan4bart.ridge_move` (default TRUE, the same
  validation and message form); compute each random-effect block's level direction v_g from `reTrms`: the block's
  n x p_g design (row i is row i's entries in its level's columns of the block's part of `Zt`), and v_g the exact
  solution of that design times v = 1 when one exists (a pivoted QR at lm's tolerance, residual zero to that
  tolerance), else none. That finds e_1 for an intercept column, (1, ..., 1) for `(0 + f | g)` and none for
  `(0 + x | g)` without matching column names (call C11). Pass the directions and `level_move` (FALSE when a user
  offset has a type other than "default") in the control and data lists. The builder checks the coefficient order
  within a level against `ParametricModel`'s level-major `b` layout.
- `ParametricModel` (src/parametric_model.hpp): stores the directions; a helper builds each block's T at a
  position without the gradient pass (factored from `eval`'s forward make_theta_L, so the two cannot drift); a
  method returns, per block in G, omega_g = K_g |w_g|^2 and a_g = sum_j w_g'z_gj / omega_g with w_g = T_g^-1 v_g (a
  triangular solve), from the position, never from a stored row (the proof's two reasons: `ridgeMove` stales the
  row, and with `keep_fits` the writer's current row is unwritten at the hook's top).
- `ParametricSampler` (src/parametric_sampler.hpp): `levelFactor(double* precision, double* location)` returning
  false when G is empty (stan4bart does not call; the proof's Declines), else (sum_g 1/omega_g)^-1 and sum_g a_g;
  `levelShift(double shift)`: step 3 of the proof (|G| normals from the chain's parametric generator, none when
  |G| = 1), z_gj -= d_g w_g for every level of every block in G, `offset_` += S, and a rebuild marked pending.
- `WalnutsSampler` (src/walnuts_sampler.cpp): `levelShift`; one rebuild serves both moves (the pending mark makes
  `run` rebuild before its transition, unless a `ridgeMove` that moved has already rebuilt), with an NDEBUG-gated
  check beside `ridgeMove`'s that the linear predictor is unchanged to 1e-10 relative (an extra; the gate is
  test (c) part 2's hook).
- Test entries, internal, beside the three of src/logdensity_export.cpp: `stan4bart_level_factor(data, par)`
  returns per block in G its v_g, w_g, omega_g and a_g, stan4bart's (precision, location), and the position moved
  by a given (S, d) with `offset_` raised by S; `stan4bart_level_move_check(data, par, seed, shift)` builds a
  WalnutsSampler at the position, applies `levelShift`, and returns the frozen sampler's position and cached log
  density beside the moved position's and its freshly evaluated log density (test (c) parts 1 and 2).
- `stepParametric` (src/init.cpp), at the top of the parametric step, before `ridgeMove`: when not warmup, the
  option on, the chain's move still active, the view carries the member, and `levelFactor` returns true, call
  `view->drawSharedLevelShift`, unless the precision or location `levelFactor` returned is not finite (a block's
  tau underflowing sends omega_g to Inf), which skips the move for that iteration, not a failure; on DBARTS_OK apply
  `levelShift(S)` (its `offset_ += S` is the update; `chain.stanOffset` is only handOff's staging buffer and is not
  written; S = 0 holds z); on DBARTS_UNSUPPORTED clear the chain's flag, no move, not a failure; on
  DBARTS_INVALID_ARGUMENT after stan4bart's own finite check (the engine's conversion overflowed) skip the move
  for that iteration as well; on any other negative value, `recordFailure` naming
  the move. The hook's existing `setOffset` at its end still runs; after call C2 it installs what the engine
  already holds, plus whatever the later transitions changed.
- Help and NEWS: the option's sentence; NEWS against 0.0-13 (the move, on by default, seeded draws of
  intercept fits change, the option).

### Fixed effects with a rank lost to centering

The proof's Fixed-effects paragraph shows the move needs no fixed-effect direction: stan4bart centers every
fixed-effect column (`center_x`), so no coefficient vector moves the linear predictor by a constant. What it
leaves is a separate defect: under `0 + f` the centered indicators sum to zero on every row, so the design loses
one rank to stan4bart's own centering, the coefficients' common level is held by their prior alone, and
`QR = TRUE` stops in `qr.solve`. Run on 120 rows, a three-level `f`, `(1 | g) + bart(x)`, stan4bart 0.0-13.1
with dbarts 0.9-34 and stan4bart 0.0.14 with dbarts 1.0.0: `y ~ 0 + f` runs with `QR = FALSE` reporting
`fa fb fc` and stops with "singular matrix 'a' in solve" with `QR = TRUE`; `y ~ f` reports `fb fc` under both.
A design collinear before centering (z and 2z) is already dropped by lme4's own check, with its message, in both
releases; lme4 itself keeps `fa fb fc` for `0 + f`, whose uncentered design has full rank. So only the rank lost
to centering is open. It is the maintainer's (call C16), drafted as one decision (fit `0 + f` as `f`, keep the
first of each dependent set as lm does with aliased columns, refuse, or keep today's `QR = FALSE` behavior);
S3 builds the ruling.

## Open points answered

| open point (board items) | answer |
|---|---|
| setOffset then a sweep rebuilds the residual | Verified in the code: the view's `setOffset` installs through [`ChainView::setOffsetHoldingScale`](../../src/bartcore/chain.hpp), which rebuilds the working response with the transform held; the next sweep's [`rollTreeResidual`](../../src/bartcore/chain.hpp) forms tree 0's residual as y_w - totalFits + mu_0[leaf], and retired: [`rollAndSetNodeAveragesFused`](../../src/bartcore/chain.hpp) forms it with the same expressions, so no residual is carried across sweeps. Under call C2 the operation itself lowers the chain's offset, so the engine is consistent after the call whether or not the hook writes an offset afterwards. |
| which leaves hold rows under weights and an active-rows mask | Membership, [`Tree::leafIsEmpty`](../../src/bartcore/tree.hpp): a row routes to its leaf whatever its weight or mask ([Why: the prior over trees must not read the mask](../design/empty-leaf-veto.md#why-the-prior-over-trees-must-not-read-the-mask)). A leaf of only masked or zero-weight rows is occupied: it is a coordinate drawn from its prior, it moves, and its precision is in P_t. The same predicate pins an empty leaf at 0 and skips it in the k statistic, so the leaves moved are exactly the coordinates. tests/cpp fixture: a leaf of only masked rows and a leaf of only zero-weight rows each move, an empty leaf stays 0. |
| the monotone leaf and priorSdForLeaf | retired: [`MonotoneConstantGaussianLeaf::priorSdForLeaf`](../../src/bartcore/model.hpp) (gone at the build, replaced by the per-tree seam) read mu only for bounds it discards; the constrained verdict that sets the sd comes from the geometry ([`monotoneBoundsFromGeometry`](../../src/bartcore/model.hpp)), so each sd is a function of the structure and k, which the move fixes; the operation reads them through the per-tree seam, one geometry build per tree. The cone is invariant under a per-tree constant. A tree with an empty leaf sits out (its empty leaves are coordinates the occupied-only shift would leave behind); call C6. The test's reference sds come from the model's definition, not from `priorSdForLeaf`. Allocation: call C8. |
| level direction among fixed effects under `0 + f` and `QR = TRUE` | None for the move (centered design). The rank lost to centering itself: S3, one answer for both settings, the maintainer's call C16. |
| the size of the gain | A hypothesis until the bar runs: [The mixing bar (S4)](#the-mixing-bar-s4). |
| the bar's scope (binary, varying slopes, several grouping factors, distinct chain starts) | Measured in S4, each its own cell, on and off. |
| the papers not reached (Hobert and Roman 2011; Yu and Meng's rejoinder) | Not needed: the proof rests on Liu and Sabatti's Theorem 1, read by both referees. Their citations stay on the board item. |

## Draws: RNG class and baselines

- dbarts, NEUTRAL. No existing caller reaches the operation; the helper refactor keeps the zero-sum step's
  arithmetic and draw order; the warm pass writes only scratch and capacity, and only for a sampler with a
  hook registered. Nothing in benchmarks/baselines/MANIFEST moves: equivalence-a11a2451 (55 scenarios), the BCF and
  multinomial equivalence files, the four seeded-drift snapshot files, and every exact gate stay as they are. The
  new move gets its own exact gates (below) and a design note, as a sampler move does.
- stan4bart, SHIFTING. Fits with a block in G draw differently from the first sampling iteration on (warmup
  draws are unchanged); fits without one, and every fit under `options(stan4bart.level_move = FALSE)`, draw as
  before bit for bit. Moves: inst/tinytest/test-reproducibility.R (replayed as a whole file on dbarts' reference
  build, arm64 macOS) and any seeded value in test-05-rng.R and the other files a builder finds pinned.
- stan4bart's posterior gate. compare-posterior.R runs against posterior-baselines-c1198b5 (current in
  stan4bart's benchmarks/baselines/MANIFEST), whose row records that its medians and MADs guard against one chain
  carrying the shared level far away: its ranef summaries, and its per-run sds of them, carry the very error the
  move removes. Fixed now, before the run: fixef, sigma and Sigma must pass as gated. A failure confined to the
  level-confounded summaries (the ranef intercepts and the forest's level; a mean outside the old band or a
  per-run sd outside [0.80, 1.25]) is not a failure of S2: those summaries are settled by test (c) part 3, the
  on/off comparison at long runs, and pass there or S2 stops. Either way, as a SHIFTING change, S2 re-records the
  posterior baseline with the move as a new MANIFEST row, posterior-baselines-<S2 commit>, the c1198b5 row marked
  superseded and kept; later gates compare against the new row. re-scale-BASELINE.csv gains a new row recorded
  with the move (its level columns are the point), the old row kept as superseded.

## Gates

Tiers by [Process by risk](README.md#process-by-risk): S1 and S2 are the engine tier (a sampler move): blind
critique, opus review running mutants, the battery of their RNG class, the full tinytest suite, sanitizers on
tests/cpp, the arm64 snapshots. S3 is R surface; S4 is gate-only. No bench-sampler.R compare: the sweep loop is
untouched and the refactored accumulation runs only under a frozen structural mixture or when a hook calls it.

### Exact tests

| gate | slice | expected |
|---|---|---|
| tests/cpp (a), the orbit alone (the proof's test (a)): frozen trees, fixed k, the test playing the code that runs the BART sampler inside a larger sampler, with two blocks (an intercept with a correlated slope, and a scalar intercept) in the non-centered chart, N = 4 x 10^4 calls with the test's step 3 after each; reference the orbit Gaussian from the joint precision, (E' Lambda E)^-1, computed without the factorization, its sds from the model's definition | S1 | each coordinate's mean within 5 standard errors and each variance ratio within 5 sds of chi^2_(N-1)/(N-1) (bound 0.035), for any seed; the same for the variance of 1'c and of each block's d, so a split error that keeps the marginals is seen; the design annihilates E |
| (a)'s fixture also: gaussian with range not 1 and with weights; probit; blocks() factors; a plain tree with an empty leaf (stays 0), a leaf holding only masked rows and a leaf holding only zero-weight rows (each moves); a stale tree (does not move); a monotone forest with and without an empty leaf; returned S = rho times the applied sum, `totalFits` moved by that sum; y_w - totalFits unchanged on every row to rounding (call C2); [`assertForestCachesMatchLeaves`](../../src/bartcore/chain.hpp) after a following sweep | S1 | as stated |
| tests/cpp: precision 0 (a flat factor) | S1 | S / rho over 4 x 10^4 calls matches the forest's own N(M, V), mean and variance within the bounds of (a) |
| tests/cpp: statuses: a combiner sampler, a two-forest sampler, a linear and a gp leaf, a variance forest, fp32 residual storage, Student-t errors, logistic; precision -1, NaN, Inf; location NaN, Inf; precision 1e300 with rho 4 (Pi overflows); no tree eligible | S1 | -1 for each of the first eight with nothing drawn (the generator's state compared) or touched; -2 for each of the next six likewise; 0 with S = 0 and no draw |
| tests/cpp, tests/cpp/test_alloc.cpp's counter: the operation through a hook on constant and monotone forests over 200 sweeps, from a fresh sampler, after a state install, and after `sampleTreesFromPrior` under the structure-freezing mixture (stale trees becoming eligible at the second hook call) | S1 | zero allocations inside the operation (call C8) |
| tests/cpp: the zero-sum step's stream after the refactor | S1 | the existing level tests in tests/cpp/test_ensemble.cpp and verify-anchors unchanged |
| tests/cpp: the operation at 1 and 4 threads | S1 | bitwise equal draws (per-chain generators) |
| exact gate (b), benchmarks/R/level-shift-exact.R, in .github/workflows/exact-gates.yaml (the proof's test (b)): a consumer compiled through the C API helper (inst/common/capiConsumer.R), frozen structures, gaussian, sigma and k fixed by the model, a test sampler around the forest, with a random intercept and slope at fixed Sigma drawing its effects from their Gaussian conditional, the move in the hook; closed form of (mu^o, b) | S1 | 8 quantities (the forest's level at one row, three intercept means, and their four sds), each within 5 batch-means standard errors over 20 batches: per quantity a t_19 tail of 8e-5, about 6e-4 per run, so it holds at any seed for practical purposes (call C20); quick mode in seconds |
| test-capi.R with inst/tinytest/capi/consumer.c: the operation from a compiled hook; S returned, fit plus offset unchanged; the three statuses; `structSize` covering the member; the token moved from 0xf41da14c3deb350d | S1 | as stated |
| stan4bart (c) part 1, stan4bart's half (the proof's test (c)): through `stan4bart_level_factor` and `logdensity_export` at a fixed position, per block (an intercept-and-slope block, one with p = 3 for the onion T, a scalar block, a `(0 + f \| g)` block on a three-level f), log p(d) - log p(0) along stan4bart's own move with `offset_` raised by d; a `(0 + x \| g)` block in the same fit | S2 | -omega_g d^2/2 + omega_g a_g d to rounding (four points); the linear predictor unmoved, the `(0 + f \| g)` block's included (a v_g of e_1 there moves it); `(0 + x \| g)` gets no direction and is never moved; stan4bart's (precision, location) the stated sums; the step-3 split's log density change equal to the product of the per-block Gaussians |
| stan4bart (c) part 2, through the test hook `stan4bart_level_move_check` (no NDEBUG dependence): after a move, the frozen sampler's position and cached log density against the moved position's | S2 | equal, and the cached log density equals the log density of the data with `offset_` raised by S at that position; the NDEBUG check beside `ridgeMove`'s stays as an extra |
| stan4bart: the move runs (the pattern test-05-rng.R uses for `stan4bart.ridge_move`): a seeded `(1 \| g)` fit, on against `options(stan4bart.level_move = FALSE)` | S2 | warmup draws and the frozen adaptation equal; the stored draws differ from the first sampling iteration on; S4's harness asserts the same per on-arm cell before it counts |
| stan4bart (c) part 3, on/off: the noise-0.5 cell of the bar, move on against off, per-fit posterior means of the fixed effects, the log group sd, sigma, the intercepts' mean and the mean fit | S4 | Welch z within the equivalence harnesses' statistical threshold |

### Identity where the move is off

| gate | slice | expected |
|---|---|---|
| dbarts equivalence trio, `--bitwise --strict-coverage`, reference build, against MANIFEST's current files; the four snapshot files | S1 | 55 identical-draws lines and no max \|z\| line; BCF and multinomial all identical; snapshots pass unchanged |
| exact gates of exact-gates.yaml, quick | S1 | all pass, plus the new one |
| dbarts, the warm pass (the trio registers no hook, so it never runs it): test-capi.R's consumer registers a hook that never calls the operation, on a constant and a monotone forest, against the same sampler run unhooked | S1 | bitwise equal draws, so the warm pass writes no state |
| stan4bart: `options(stan4bart.level_move = FALSE)` against the base build (reference build), continuous and binary, chains 1 and 3 | S2 | bitwise equal every stored block |
| stan4bart, move on: a fit with no random effects, one with only `(0 + x \| g)`, one each with a user offset of type "bart", "ranef", "fixef" and "parametric", one with a linear leaf | S2 | bitwise equal to the base build |
| stan4bart: a monotone fit (`bart_args = list(monotone = ...)`) with `options(stan4bart.level_move = FALSE)`, against the base build (stan4bart's hook runs the warm pass on the monotone leaf's scratch) | S2 | bitwise equal every stored block |
| stan4bart, move on: warmup draws (`keep_fits` with warmup stored, or the callback) | S2 | equal to the base build through warmup |

### The mixing bar (S4)

The project's own bar (memo-mcmc's, fixed before any run): the intercepts' mean has R-hat above 1.01 in at most 5
of 100 fits per cell. R-hat is the rank-normalized split form (stan4bart's `split_rhat`, which matches
posterior::rhat), the form and the 1.01 threshold Vehtari, Gelman, Simpson, Carpenter and Buerkner (2021)
recommend (read: their recommendations for practice set R-hat below 1.01, and their review of R-hat asks that
chains be initialized with diffuse starting values, which is why distinct starts are a cell); the diagnosis's
counts used the classic unsplit form, so the off arm is re-measured (call C17). At 4 chains x 4000 the bar asks, roughly, for a level ESS of a few hundred.

Design, from the diagnosis's harness (`mk` in scratch/s4b-level-diag/p2/farrate.R): n 500, 20 groups (group sd
0.7), two fixed-effect covariates and a forest on one smooth term, 50 trees, 4 chains, 1000 warmup, 4000 kept, cores 1
inside each fit, two fits at a time; the data fixed (seed 7), the sampler seed 1 to 100. The bar's operating
characteristic: a cell whose true rate is exactly 5 percent passes "at most 5 of 100" with probability 0.62, so the
bar is set for a move that brings the rate well under 5 percent, not to it.

| cell | formula change | noise cells | quantity barred |
|---|---|---|---|
| primary | `(1 \| g)` | 0.02, 0.1, 0.5 | intercepts' mean |
| binary | probit on the same linear predictor | one | intercepts' mean |
| varying slopes | `(1 + x1 \| g)`, slope sd 0.5 | 0.02, 0.1, 0.5 | intercepts' mean (slopes' mean reported) |
| two factors | `(1 \| g) + (1 \| h)`, h of 10 levels crossed, sd 0.5 | 0.02, 0.1, 0.5 | each factor's intercepts' mean, barred separately |
| distinct starts | primary, uncentered uniform start (a scratch prototype, call C18) | 0.02, 0.1, 0.5 | intercepts' mean |

Arms and stopping (13 cells): move on, 100 fits per cell, a cell stopping as failed at its sixth fit over 1.01;
move off, 25 fits per cell, extended to 100 where the on arm's count exceeds 5 or the off count at 25 is under
10 (the noise-0.5 primary cell runs 100 off either way, for the on/off posterior gate). Before any count, the
harness checks in each on-arm cell that the move ran (the first sampling draw differs from the off arm's at the
same seed). Decision rule, fixed now: S2's default-on stands when the three primary cells pass and no scope cell
is worse on than off (one-sided Fisher p < 0.05, one test per scope cell and barred quantity, uncorrected: correction would matter only where
on and off are close, and a close cell is reported either way); a scope cell over the bar but not worse is
reported as the move's limit (the proof's "second flat
direction", a leaf whose rows are whole groups, is the first suspect); a primary cell over the bar goes to the
maintainer with its counts before stan4bart merges.

Cost on the laptop at 2 cores, from the diagnosis's median of 2.6 to 2.7 s per fit of this design (5000 sweeps x 4
chains): the slopes and two-factor cells taken at 1.3 times that, binary at 1.

| arm | fits | fit-seconds | wall at 2 cores |
|---|---|---|---|
| on, 13 cells x 100 | 1300 | ~3900 | ~33 min |
| off, 13 x 25, plus the noise-0.5 primary to 100 | 400 | ~1200 | ~10 min |
| off extensions (worst case, every cell to 100) | up to 900 | up to ~2700 | up to ~23 min |

About 45 minutes expected, 65 at worst. Before the main run, 4 fits per cell are timed and this table is redone
(memory compute-runs-stop-when-confident's sizing audit). An x86 box would take the run to a few minutes on its
cores, and could afford 400 fits per cell (at 5 of 100 the two-sided 95 percent Clopper-Pearson upper bound on the
true rate is 11.3 percent; at 20 of 400, 7.6), and an x86 reading; neither changes the decision, so the laptop run stands.

### Mutants the review runs

From the proof's (a): drop the factor the caller passes; omit the rho conversion; flip the sign of S; the uniform split with
the per-tree P_t; skip the `totalFits` update; count an empty leaf in P_t (on a small tree, two or three leaves,
one empty); shift an empty leaf (caught by the assertion it stays 0). Added here, in dbarts: skip the offset write
of call C2 (caught by the y_w - totalFits check and by (b)); move a monotone tree that has an empty leaf; read the
monotone sds through `monotoneNeighborBounds` again (caught by the allocation case after `sampleTreesFromPrior`);
drop the finite check on Pi (caught by the 1e300 status case). In stan4bart, against (c) parts 1 and 2: w_g taken
as e_1/T_00 instead of T_g^-1 v_g (referee 1: the linear predictor moves by 1.42 on its fixture), and e_1 as the
`(0 + f | g)` block's direction; stan4bart's precision as K/Sigma_11; the step-3 split passing one block's factor
and moving both; the rebuild skipped. Against (c) part 3 at its planned size (the noise-0.5 cell, 100 fits per
arm), the hook glue, which parts 1 and 2 cannot see: the move placed after `run()` but before `setBartOffset`;
`levelShift(-S)`; the factor computed from `sample_writer.x_curr` instead of the position. Each must fail a gate
above. If one of the last three survives part 3, S2 adds an exact end-to-end check: (b)'s closed form through
stan4bart with the BART structure frozen through `bart_args`, if it can be frozen there, and otherwise reports the
surviving mutant before merging.

## Slices and sizes

Planned lines, then the forecast at the house's record (tests at 2.5 times, the rest at 1.3, as
threaded-chains): dbarts ~240 package, ~740 tests, forecast ~2160; stan4bart ~325 package, ~390 tests,
forecast ~1400. The board's "about 150 lines in dbarts and 150 in stan4bart" counted package code without the
header text, the warm pass, the per-tree seam, the refusals, the fixed-effect slice, the test entries or the
R-side level directions. Stop and report when package code passes 1.5 times its figure (dbarts ~360, stan4bart
~490).

| slice | tier | package code | tests | docs, help, records |
|---|---|---|---|---|
| S1 dbarts: helper, per-tree seam, operation, refusals, warm pass, bridge, header | engine | engine ~145, bridge ~45, header ~50 | tests/cpp ~380, consumer and test-capi.R ~140, exact gate ~220 | design note (the proof moved, ~470), architecture and bart-as-a-component ~15, NEWS ~3 |
| S2 stan4bart's half | engine | C++ ~245 (test entries ~40), R ~50 | ~340 ((c) parts 1 and 2, the run test, statuses, identities, option) | help and NEWS ~25, snapshots replayed, posterior baseline re-recorded |
| S3 stan4bart fixed-effect rank, call C16 ruled (a) | R surface | R ~30 (~15 under the recommended option) | ~50 | help and NEWS ~15 |
| S4 the bar | gate-only | harness ~200 (stan4bart benchmarks/R/bench-level.R) | runs ~1 hour, plus ~7 minutes for S2's three part-3 mutants, laptop | results here and in re-scale-mixing.md, MANIFEST rows ~60 |

## Order

1. S1 on dbarts branch `level-shift-capi` off main; review with mutants; gates; the proof moves to
   docs/design/level-shift-capi.md and its calls go to the ledger with this plan's.
2. S2 on a stan4bart branch building against S1's library; review with mutants; gates. S4's harness is written
   alongside, since the review runs the three hook-glue mutants through its noise-0.5 cell. A defect S2 finds in
   the operation is fixed on the dbarts branch and re-gated there.
3. The dbarts branch merges once, green, after S2's gates pass against it (as threaded-chains did: a release never
   freezes an operation no consumer has run).
4. S4 against S2's tip; its decision rule settles default-on before stan4bart merges.
5. S3 once the maintainer rules call C16, on its own stan4bart branch (file-disjoint from S2 but for
   `stan4bart_fit.R`, where it touches `center_x`'s caller and S2 the control list; rebase in order). If the
   ruling has not come by the close-out, stan4bart merges S2 and S4 without it.
6. stan4bart merges once, S2, S3 (when ruled) and S4's records together.
7. Against capi-sampler-info (dec-B902, board order 54, after this item's 44): S1 lands first. Both rewrite
   dbarts.h before 1.0-0; capi-sampler-info rebases onto S1, re-bakes `DBARTS_C_API_HASH` and updates
   test-capi.R's token check. The view operation is outside its DBARTS_C_API_LIST changes.

## Calls

Each with its alternative. Marked "maintainer" where it changes what a user sees; those are not settled here.

- C1. Shape: a chain-view operation, scalar per call (the proof's call 1). Alternative: a DBARTS_C_API_LIST entry
  with per-chain arrays, which dec-B902 refuses during a run, where stan4bart's step lives.
- C2. The operation lowers the chain's own offset by S, so the engine's fit plus offset is unchanged by the call
  alone; it writes the per-chain buffer `setOffset` already uses, an O(n) pass. This revises the proof's call 2,
  whose recommendation (a per-chain flag; the engine fails the run when a hook returns with a shift after its
  last offset write) has no way to report: a hook's failure is recorded in the caller's own context, so an
  engine-originated failure would stop the run with nothing saying why, and a deferred error after the join is
  what dec-B902 retires. Alternatives: the proof's flag; or the contract alone, where a hook that shifts and writes
  no offset leaves the engine's likelihood off by S, silently.
- C3. The split across trees: the random split (the proof's call 3, the largest block, |E| + 1 normals).
  Alternative: the fixed split S v/V (one normal, the same marginal of S, a smaller block).
- C4. The returned shift is the applied sum, rho fl(1'c) (the proof's call 4). Alternative: the drawn rho S_int,
  leaving a rounding gap between the two sides.
- C5. Stale trees sit out one by one (the proof's call 5). Alternative: refuse the call when any tree is stale.
- C6. The monotone leaf is accepted, a tree with an empty leaf sitting out (the proof's call 6). Alternatives:
  UNSUPPORTED for the monotone leaf (the board item's original text), losing the move for stan4bart's monotone
  fits; or moving every leaf of a monotone tree, empty ones included, which changes what a test row
  in an empty leaf reads.
- C7. Infinite precision is refused (the proof's call 7). Alternative: treat it as the zero-sum step.
- C8. No allocation by construction: the four buffers named under [Engine (S1), by symbol](#engine-s1-by-symbol),
  each sized before the hook can call (the warm pass, `reserveForMove`, the sweep's own monotone leaf draw), with
  the monotone sds read through the per-tree seam; pinned by tests/cpp's allocation counter, including the case
  after `sampleTreesFromPrior` under a frozen mixture. Alternative: allow allocation, catch it before any write and return a new status, an ABI
  addition for a failure the construction rules out.
- C9. Names: `drawSharedLevelShift` for the view member and the engine virtual alike, so one name means one move
  everywhere; the zero-sum step keeps `Chain::drawLevelShift`, which no consumer sees. Alternatives: the shorter
  `drawLevelShift` in the header, which is the zero-sum step's name inside the engine; or renaming the zero-sum
  step.
- C10. Accepted only where the proof was checked: a gaussian response with normal errors (weights allowed) or a
  probit response, one mean forest, double residual storage, no variance forest; everything else answers
  UNSUPPORTED. The proof's invariance argument reads as if it covers every family whose rows read the forest and
  offset through their sum, but it was checked only for gaussian and probit, and the latent families (logistic,
  ordinal, negative binomial, AFT, Student-t) rebuild working responses from latents that no gate here exercises;
  widening later changes no signature. Alternative: accept every family a hook reaches, with each family, the
  variance forest and fp32 storage added to (a)'s fixture and, for a latent family, an invariance check on its log
  likelihood at f + o. Widened 2026-12-13 by stan4bart's logistic-family plan, slice S0, to the logistic response,
  binary or binomial, with counts and the mask: the design note's "A logistic response" derives it, and (a)'s
  fixture and the exact gate's logistic arms carry it. The ordinal, negative binomial, AFT and Student-t
  responses stay UNSUPPORTED.
- C11. stan4bart moves every block with a level direction, found by solving the block's design for the constant,
  so `(0 + f | g)` is included. Alternative: only blocks with an "(Intercept)" column (both exact; the proof).
- C12 (maintainer, recorded as a call at the build). On by default in stan4bart;
  `options(stan4bart.level_move = FALSE)` turns it off. Every seeded fit with such a block changes its draws; no
  estimate changes in expectation. Alternatives: opt-in; a formal argument; the name `stan4bart.level_shift`.
- C13. Sampling only. Alternative: warmup too, which needs a position setter on AdaptiveWalnuts (a vendored
  patch); the first sampling iteration redraws the level from its orbit conditional anyway.
- C14. C only: no R method on `dbartsSampler`. Alternative: an R method for R loops, a later separate call.
- C15. stan4bart does not call where a user offset replaces the forest (`offset_type = "bart"`) or the random effects
  ("ranef", "parametric"); under "default" and "fixef" it does (the proof's table). Alternative: none exact; there is
  no forest, or no group intercept, to move.
- C16 (maintainer, ruled (a), dec-B912; S3 builds it). What a fixed-effect design that loses a rank to stan4bart's
  centering reports, `0 + f` its common case. Options drafted for the maintainer: fit `0 + f` as `f` (reports
  `fb fc`, the same as `y ~ f`, with a message), recommended; keep the first of each dependent set, as lm does
  with aliased columns (`fa fb`); refuse naming the cause and the repair; keep today's `QR = FALSE` behavior
  (`fa fb fc`, their common level set by the prior) with only the `QR = TRUE` error replaced by a message. lme4 is
  no precedent here: it keeps `fa fb fc` for `0 + f`, whose uncentered design has full rank.
- C17. Rank-normalized split R-hat for the bar, the off arm re-measured. Alternative: the diagnosis's classic
  unsplit form, keeping its counts comparable but not the published form.
- C18. Distinct starts measured with a scratch prototype build (centering of the start disabled), no package
  code. Alternative: a test-only option in stan4bart, as `stan4bart.chunk` is.
- C19. The bar's decision rule as stated under [The mixing bar (S4)](#the-mixing-bar-s4); the move lands on its
  exact gates whatever the bar reads. Alternative: the bar gating the merge of S2 itself.
- C20. The R-side exact test is an exact gate in benchmarks/R run by exact-gates.yaml on the shipped build: its
  5-standard-error bounds hold at any seed, so it needs no pinning. Alternative: a tinytest pinned to the
  reference build, as the snapshots are, which CRAN never runs.
- C21. dbarts merges after S2's gates pass against it. Alternative: merge S1 on its own gates.
- C22. stan4bart skips the move for an iteration whose factor is not finite, or that the engine refuses as not
  finite after conversion, and goes on; only an unexpected status fails the fit. Alternative: fail the fit, which
  ends a run over a step that leaves the posterior intact when skipped (a skipped step is the identity).
- C23. A failure of stan4bart's posterior gate confined to level-confounded summaries is settled by test (c)
  part 3, and the posterior baseline is re-recorded with the move. Alternative: hold S2 to the c1198b5 bands,
  which were set by runs whose level did not mix.

## Risks and what I am least sure of

- The bar may fail: the level also couples to tau and to the leaves through their priors, and the second flat
  direction is not drawn. The exact gates do not depend on it; the decision rule says what happens.
- Call C8's premise, that the sweep's own monotone leaf draw has built each tree's geometry before the hook
  fires in that sweep, is read from the code, not run; the allocation gate, with its case after
  `sampleTreesFromPrior`, is what settles it, and C8's alternative is the fallback.
- The block-design reconstruction from lme4's `Zt` (coefficient order within a level) is the most likely place
  for an error in stan4bart; test (c) part 1 and the mutant on w_g are what catch it.
- At 1.01 the split R-hat flags a fit when the level's ESS is a few hundred or less; if the move lifts it to about
  that and no further, cells will sit near the bar and their counts will be noisy at 100 fits.

## Verification

    # S1, its own library, shipped then reference
    R CMD INSTALL --preclean -l scratch/libs/<prefix>-ship .
    cd tests/cpp && make && ./test_bartcore            # and the ASan/UBSan build of the README's Gate hygiene
    Rscript benchmarks/R/mutation-battery.R verify-anchors
    Rscript benchmarks/R/level-shift-exact.R quick     # exit 0
    R CMD INSTALL --preclean --configure-args=--enable-reference-build -l scratch/libs/<prefix>-ref .
    Rscript benchmarks/R/equivalence.R compare benchmarks/baselines/equivalence-a11a2451.rds \
      --bitwise --strict-coverage                      # 55 identical-draws lines, no max |z| line
    # plus the BCF and multinomial compares, the four snapshot files, the full suite, the cheap chain

    # S2, stan4bart against S1's library
    R_LIBS=<S1 lib> R CMD INSTALL --preclean -l <s4b lib> .
    tinytest::test_package("stan4bart")                # test-reproducibility.R replayed on the reference build
    Rscript benchmarks/R/compare-posterior.R           # against posterior-baselines-c1198b5: fixef, sigma, Sigma
                                                       # pass; then a new baseline row recorded with the move

    # S4
    Rscript benchmarks/R/bench-level.R <cell> <arm> <seeds>   # move-ran check, then counts per cell
