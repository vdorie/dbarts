# linear-leaf-square-root-factor: the linear leaf factors its ridge regression by Givens rotations at every k

Status: PLANNED 2026-12-13 on main 71b7a2fa0, for board item linear-leaf-large-offset (dec-B928 option (e),
dec-A549 call 7). Decision-gated: D1 ([Decision](#decision)) (what the factor costs a linear-leaf fit) is the
maintainer's. The build waits for k-infinite-draw (dec-B927) to land; this plan is written against main and
the builder rebases onto main once that branch is in.

agent: one opus implementer for S1; one opus reviewer who runs the mutants under [Verification](#verification).
S0 needs a builder with access to the x86 box; it is a measurement tool, not a gate, and takes no review.
rng: SHIFTING for linear leaves (every linear-leaf draw moves by rounding; the posterior does not), NEUTRAL
for everything else, the gp commit included. Linear leaves are new in 1.0-0, so nothing shipped is owed
bitwise.
window: after k-infinite-draw lands (both edit src/bartcore/model.hpp); before non-finite-sweep-check, whose
NaN rule this slice must not pre-empt (call C3).
budget: S0 about 200 lines (a kernel bench, no package code). S1 about 120 engine lines added and 200 removed
under D1 (a) (the crossproduct cache goes), 30 gp lines, 300 test lines, 60 doc lines, one baseline file.

## Goal

A linear leaf's score and posterior draw are finite at every k > 0 and right to rounding wherever double
precision can tell the ridge from the data, the band below k / scale of about 1e-8 included, where today a
leaf whose covariate has no spread takes the square root of a negative pivot and its NaN spreads through
the chain; past that, the exact posterior of the leaf's data perturbed in the last bits. The factor is built as the QR factor of the weighted,
ridge-augmented design by Givens rotations, so every pivot is a sum of squares and never below the square
root of the ridge. The gp leaf's draw loses its two C++ nits and gains a tests/cpp pin on its switch point.

## Context

- The defect (diagnosis, scratch/llo-diag/report.md, run on main 1215a750f): in
  [`choleskyDecompose`](../../src/bartcore/model.hpp), called from
  [`LinearGaussianLeaf::logIntegratedLikelihoodForNode`](../../src/bartcore/model.hpp) and
  [`LinearGaussianLeaf::drawFromPosteriorForNode`](../../src/bartcore/model.hpp), the second pivot of
  U'WU + ridge I is Sum w u^2 + ridge - L21^2, whose true value is about the ridge while the rounding of
  Sum w u^2 is larger once k / scale is below about 1e-8. Reached by a leaf of one row or of tied covariate
  values: logistic `linear("xd", k = chi(1.5, 1e-8))` on a 4-level column gave 15600 of 16000 non-finite
  train fits; a gaussian fit at chi(1.5, 1e-10) gives NaN scores, so moves are silently rejected; a logistic
  fit at an offset of 1e8 or more drives k into the band. Above the NaN band the pivot is partly wrong (about 6% at k near 1e-7).
- The rule: dec-B928 (e). The square-root factor at every k (dec-A549 call 7), not the fallback the
  diagnosis also offered (the stable path only where a pivot falls below the ridge). Gill, Golub, Murray and
  Saunders (1974) read first: done, all 31 pages (scratch/papers/gill_golub-1974.pdf).
- The gp leaf's house pattern at small k (dec-A548): one predicate for score and draw
  ([`GPGaussianLeaf::priorIsVague`](../../src/bartcore/model.hpp)), the draw in a form that does not cancel
  ([`GPGaussianLeaf::drawByMatheronsRule`](../../src/bartcore/model.hpp)), a NaN k left NaN, published
  sources only.
- The crossproduct cache ([`LinearGaussianLeaf::CachedNodeStatistics`](../../src/bartcore/model.hpp),
  [`LinearGaussianLeaf::lookupCrossproduct`](../../src/bartcore/model.hpp),
  [`LinearGaussianLeaf::storeCrossproduct`](../../src/bartcore/model.hpp),
  [`LinearGaussianLeaf::releaseStaleStatisticsEntries`](../../src/bartcore/model.hpp)) keeps U'WU per leaf
  across sweeps; [linear-leaf-reuse.md](archive/linear-leaf-reuse.md) measured the leaf statistic pass at
  88 to 93% of a linear-leaf sweep and the cache's gain at 18 to 35%. The chain drops it through
  [`invalidateStatistics`](../../src/bartcore/chain.hpp) at five sites (weights, the per-sweep Polya-Gamma
  refresh), so on latent families it lives one sweep.
- Board follow-up 2 (gpk0-review items 7 and 8, dec-A548 call 13): s^2 is computed twice (in
  drawByMatheronsRule and in priorIsVague); epsScratch_ is reused to hold z - e0 after its normals are spent;
  mutants T1 and T2 (the noise-form switch moved 100-fold either way) pass tests/cpp and are caught only by
  the wtgp bitwise compare.
- Process: engine tier ([Process by risk](README.md#process-by-risk)); shifting class
  ([RNG classes and their gates](README.md#rng-classes-and-their-gates)).

### What the paper gives, and what is ours

Taken from Gill, Golub, Murray and Saunders, "Methods for modifying matrix factorizations", Math. Comp. 28
(1974) 505-535, doi:10.1090/S0025-5718-1974-0343558-6:

- The Givens matrix and its choice of c and s, eq. (4), section 2.1: rho^2 = z1^2 + z2^2, c = z1 / rho,
  s = z2 / rho. The plan takes rho >= 0, so every diagonal of R is positive and R' is the Cholesky factor
  the code holds today; with R started at rho0 I (below) the rotated diagonal entry z1 is always positive,
  so the paper's rho = sign(z1) sqrt(rho^2) gives the same.
- Page 508: "it may be advisable ... to modify the computation of rho to avoid underflow difficulties"
  (call C2).
- Section 5.1, pages 529-531: adding a row a' to A with QA = [R; 0] by a sequence of Givens matrices, each
  zeroing one element of the new row, without Q ("adding a row to A is simple because Q was not required in
  any case"). The leaf's factor is exactly this, one row at a time.
- Section 3, Method C3, pages 520-521: the same reduction read as the rank-one update R'R + alpha z z',
  alpha > 0. Page 519 on Algorithm C2: because a pivot "is computed as a sum of squares, this expression
  guarantees that the computed [pivot] can never become negative", where the classical form (C1) can lose
  positivity near singularity.
- Page 532: building R by forming A'A and its Cholesky factor "is numerically less satisfactory than
  computing R using orthogonal matrices": the paper's own statement of the defect.

Ours, with no published source read here: carrying the response as an extra column through the same
rotations (the paper's A may have any columns; appending W^1/2 z is the least-squares use of section 5.1),
the bound that follows from it (the quadratic form never exceeds z'Wz, Q being orthogonal), the ridge rows
placed first, the error sizes below (measured, not derived), and the k = Inf limit. Wilkinson (1965,
pp. 131-152), which the paper cites for the rotations' numerical properties, was not read; no claim here
rests on it. West (1979) was not read (optional; the closed form it would support is the intercept-only
alternative the ruling set aside). Nothing here is a new sampling construction: the draw is the present
Gaussian draw through a factor of the precision, so no proof note is owed (the blind critique checks the
algebra below).

## Design

Notation as in the code: p = q + 1 coefficients, row i of the leaf's design x_i = (1, u_i), weight w_i,
response z_i (the partial residual), sigma^2 the residual variance, tau = (k / scale)^2,
ridge = tau sigma^2, M = U'WU + ridge I, b = U'Wz. Write rho0 = (k / scale) sigma, the square root of the
ridge, computed directly (not as sqrt(ridge), which underflows first).

The factor. R (p x p upper triangular, stored as L = R' in the row-major lower triangle the solves already
read) and c (length p) are the R factor and the first p entries of Q'[W^1/2 z; 0] for the stacked system

    [ rho0 I     | 0       ]
    [ W^1/2 U    | W^1/2 z ]

built row by row with Givens rotations (section 5.1): start from R = rho0 I and c = 0 (the ridge rows
first, which need no rotation: call C1), then for each member row, in member order,
rotate (sqrt(w_i) x_i, sqrt(w_i) z_i) into (R, c), column by column, each rotation zeroing one entry of the
row and updating the rest of the row, the matching row of R and the matching entry of c. A row with w_i = 0
is all zeros and changes nothing.

In exact arithmetic R'R = M and R'c = b, and R's diagonal is positive, so R' is the Cholesky factor of M
(unique with a positive diagonal) and c = R'^-1 b: exactly the L and v = L^-1 b the code computes today.
Score and draw are therefore the same functions of the same normals; only rounding moves.

- Score: p log rho0 - Sum_j log R_jj + 0.5 ||c||^2 / sigma^2, today's formula with log det and the
  quadratic form read off (R, c). The prior term uses the same rho0 that seeds R, so a leaf whose rows all
  have zero weight scores exactly 0 with no special case (the guard on the leading entry of U'WU goes).
- Draw: (b0, b) = R^-1 (c + sigma eps), eps the p standard normals in coordinate order as today:
  solveLowerTriangularTransposed on L, the forward solve gone (c is v). Mean R^-1 c = M^-1 b, covariance
  sigma^2 M^-1.
- Floating point: every diagonal of R is a root of a sum of squares that includes rho0^2, so R_jj >= rho0
  (to one rounding) for every k > 0, and no pivot is negative, zero or NaN while rho0 is a positive double.
  ||c||^2 <= z'Wz, since c is part of an orthogonal transform of W^1/2 z: the score's quadratic form is
  bounded whatever the conditioning.
- The norm: rho = sqrt(x^2 + y^2) where x^2 + y^2 is a normal, finite double, and std::hypot(x, y)
  otherwise (call C2), so rho0 down to the smallest doubles and up to DBL_MAX works.
- The k = Inf limit: where rho0 is infinite (k = Inf), the score is 0 and the draw writes 0 after consuming
  the p normals a finite k consumes, as today. One predicate serves both; a NaN k is not infinite and
  propagates (call C3). Between k / scale of about 1e154 (where today the ridge
  overflows to Inf) and Inf the factor now runs and draws the posterior's tiny values (about 1e-300 at
  k / scale 1e300) in place of today's exact 0; the score stays 0 to rounding.
- Empty leaves keep their early return in the draw (no normals consumed, pinned by
  [`testLinearLeafDraw`](../../tests/cpp/test_model.cpp)).

Where it lives: one free function beside the dense primitives (say `addRowByGivens(l, p, row, response,
projection)`), the linear leaf's own; [`choleskyDecompose`](../../src/bartcore/model.hpp) stays for the gp
leaf, as the diagnosis asked. The forward solve [`solveLowerTriangular`](../../src/bartcore/model.hpp)
keeps its gp callers.

Under D1 (a) the leaf statistic pass is the factor itself: [`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp)
becomes the rotation pass and the crossproduct cache, its budget, prune, test peer hooks and the chain's
five invalidateStatistics calls are removed. Under (b) or (c) see [Decision](#decision).

### Accuracy, measured

A standalone probe (scratch/llo-plan/probe/factor*.cpp, clang -O2 as R builds, arm64, sigma = 1, logs
beside it) scored leaves by today's Cholesky, by Givens with the response accumulated as b today ((b)
below), and by Givens with the response rotated (the design above), against closed forms (a one-row or tied
leaf: score = log rho0 - 0.5 log(W |x|^2 + rho0^2) + 0.5 (Sum w z)^2 |x|^2 / (W |x|^2 + rho0^2)) and a
double-double reference. Absolute score error:

| leaf | k / scale | Cholesky | Givens, b accumulated | Givens, z rotated |
|---|---|---|---|---|
| one row | 1e-8 | 2.5e-2 | 4e-15 | 4e-15 |
| one row | 1e-12 | 8.9 | 1.0e-10 | 0 |
| one row | 1e-20 | 27 | 1.0e6 | 0 |
| one row | 1e-200 | not run | Inf | 0 (NaN with plain sqrt) |
| 24 tied rows | 1e-8 | NaN | 4e-15 | 4e-15 |
| 24 tied rows | 1e-12 | NaN | 2.2e-7 | 2.6e-7 |
| 24 tied rows | 1e-16 | NaN | 1.9 | 2.0 |
| 10000 tied rows | 1e-12 | 15 | 6.5e-3 | 1.9e-2 |
| 1000 tied rows, q = 4 | 1e-12 | NaN | 2.2e-4 | 2.1e-4 |
| collinear q = 2, 50 rows | 1e-12 | NaN | 1.2e-6 | 1.6e-6 |
| 5 rows, q = 8 (fewer rows than coefficients) | 1e-12 | NaN | 1.1e-7 | 2.1e-8 |
| 50 untied rows, q = 1 | 1 to 1e-16 | <= 4e-16 | <= 1.3e-15 | <= 8.9e-16 |
| 200 untied rows, q = 16 | 0.5 | - | - | 7.1e-15 |

Both Givens forms end the NaN band and agree down to k / scale of about 1e-12. Below about
eps sqrt(Sum w |x|^2) / sigma (about 1e-14 for a thousand tied rows) a rank-deficient leaf of two or more
rows (ties, collinear columns, fewer rows than coefficients) is no longer exact in either form: the rotations leave a pivot of rounding size where the exact
one is rho0. With z rotated the result is the exact posterior of the leaf's data perturbed in the last bits
and its error grows only as the log of 1 / k; with b accumulated the quadratic form takes the rounding of b
in the leaf's null direction divided by the ridge and grows as 1 / k^2 without bound, to a score of +Inf
(a move to such a tree always accepted); by the same analysis (ours, not run) the draw's mean in that
direction grows as 1 / k^2 and leaks into training fits at about eps times its size, finite values the
per-sweep check cannot see. That band needs a k prior scale or offset about a
million times past the one the diagnosis found.

### Cost, measured and estimated

Nanoseconds per leaf call (statistics, factor, forward solve or its replacement), the same probe, arm64,
single thread, k / scale 0.5. "Hit" is today's path when the leaf's U'WU is cached (32 rows or more,
members unchanged).

| p | rows | today, miss | today, hit | (b) hit | (a) z rotated | (a) / miss | (a) / hit |
|---|---|---|---|---|---|---|---|
| 2 | 8 | 61 | 40 | 46 | 151 | 2.5 | 3.8 |
| 2 | 64 | 399 | 309 | 331 | 1122 | 2.8 | 3.6 |
| 2 | 512 | 3289 | 2646 | 2654 | 8554 | 2.6 | 3.2 |
| 5 | 64 | 1012 | 559 | 675 | 2991 | 3.0 | 5.4 |
| 5 | 512 | 7131 | 4081 | 4169 | 23868 | 3.3 | 5.8 |
| 9 | 64 | 1758 | 407 | 835 | 7297 | 4.2 | 18 |
| 17 | 64 | 4004 | 889 | 2695 | 16852 | 4.2 | 19 |

A miss under (b) costs what (a) does, less the response column (2.5 to 4.5 times today's miss). At one
row (a) is within 1.2 times of today at p up to 9 and faster above (no p^3 ridge step). std::hypot on every rotation
would add 1.2 to 1.45 times; the guarded norm adds a compare. On main (scratch/libs/llo-main, read only), a
gaussian fit of n = 2000, 75 trees, 500 sweeps takes 0.16 s with constant leaves, 1.20 s with one linear
covariate and 2.68 s with four: the leaf pass dominates, as linear-leaf-reuse measured. Estimated from the
two tables, not measured: a linear-leaf fit at q = 1 is about 3 to 4 times slower under (a), 4 to 6 times
at q = 4; under (b) about 1.3 to 2 times on gaussian fits whose draw pass mostly hits the cache, and about
2.5 times on latent families, whose cache lives one sweep. S0 replaces these with x86 numbers.

## Decision

D1, for the maintainer (fit time is what a user sees). The ruled Givens factor costs more than the
Cholesky per row, by any route, because each row is rotated in at p^2 multiplies, p roots and p divides
where today it is accumulated at p^2 / 2 multiply-adds. The routes differ in what they keep:

- (a) the response rotated with the design, no cache (recommended). Finite and exact at every k > 0 for
  untied leaves; for tied leaves, the exact posterior of rounding-perturbed data, the quadratic form never
  above z'Wz. Removes the crossproduct cache (about 200 engine lines and its memory, up to 256 MB a fit). Fits
  about 3 to 4 times slower at q = 1 (estimate).
- (b) the design rotated, its R cached across sweeps as U'WU is now, the response accumulated as today.
  Ends the NaN band and is as accurate as (a) down to about k / scale 1e-12; below it the score grows as
  1 / k^2 to +Inf and fits go wrong unseen. Fits about 1.3 to 2.5 times slower (estimate).
- (c) as (a), with the cache keeping each leaf's data rotations (2p numbers a row) so a hit replays them on
  z: (a)'s accuracy, hits at an estimated 1.5 to 3 times today's, cache memory from 4 bytes a member to
  4 + 16p. Not measured; the most code of the three.

Recommendation (a): it is the only route that returns the posterior of the data the leaf holds at every k,
which is dec-B928's reason for the square-root factor, and the simplest code. What would change it: S0's x86
fit-level ratio at q = 1 well above the estimate, or the maintainer weighing ordinary-k fit time above the
band below 1e-12; then (b), with that band named in the design note. The speedups that keep (a)'s shape
(square-root-free rotations, Gentleman 1973, unread; two or four interleaved partial factors merged at the
end, which breaks the per-row dependency chain) are follow-ups, not this slice.

## Constraints

- dbarts.h unchanged; no R surface, help or NEWS change (linear leaves are new in 1.0-0).
- choleskyDecompose and every gp path unchanged in value; the gp commit is bitwise on all scenarios.
- Constant, monotone, gp and variance leaves draw bitwise as before.
- Same normals in the same order for every linear-leaf draw (p per non-empty leaf, none for an empty one,
  p at k = Inf).
- No threshold on k or on a pivot; the only branches are the k = Inf limit and the norm's guard.
- Out of scope: [What the plan leaves out](#what-the-plan-leaves-out).

## Slices

### S0: the kernel bench and the x86 numbers (gate-only tier; no package code)

benchmarks/kernels/linear_leaf_factor.cpp, built by the kernels Makefile: today's miss and hit paths, (a),
(b) hit and miss, and (c)'s replay, at p in {2, 3, 5, 9, 17} and leaf sizes {1, 8, 32, 64, 512, 4096},
taken from the probe. Run on the x86 box per benchmarks/README.md, "The x86 leg" (idle /proc/loadavg first,
a private library, the exact sha), and once on arm64. With the 88 to 93% share, the table gives each
route's fit-level estimate; the builder states them, and D1 goes to the maintainer with them. A
measurement tool under benchmarks/, no package code and no CI gate: no review; it compiles warning-free
under the kernels Makefile.

### S1: the factor, and the gp nits and pin (engine tier, changes draws)

Two commits, gp first so the partition is clean.

Commit 1 (NEUTRAL, bitwise on every scenario):

1. drawByMatheronsRule computes the prior variance s^2 (1 + nugget) once and passes it to the vagueness
   test (priorIsVague keeps its meaning and its NaN behavior).
2. z - e0 gets its own named scratch in place of epsScratch_'s second use (call C9).
3. The noise-form switch becomes one named predicate, `takesNoiseForm(priorVariance, minNoise)`, and
   tests/cpp gains (new) testGPLeafNoiseFormSwitch: (i) the predicate at priorVariance = minNoise times
   (1 - 2^-50) and (1 + 2^-50); (ii) a draw at k placing the prior variance at 1.5 and at 1 / 1.5 times the
   smallest noise variance, each compared bitwise with both forms evaluated in the test from the same
   normals through the same primitives, asserting that the two forms differ there (so the pin is not
   vacuous) and that the draw equals the form its side names. T1 and T2 must fail it.

Commit 2 (SHIFTING for linear leaves), under D1 (a):

4. The rotation function and its Doxygen (LLVM house style): the stacked system, rho >= 0, the guarded
   norm, the R_jj >= rho0 guarantee, the ||c||^2 <= z'Wz bound, citing Gill et al. (1974) section 5.1 by
   name.
5. logIntegratedLikelihoodForNode and drawFromPosteriorForNode on (R, c) as in [Design](#design); the
   zero-total-weight guard and the forward solve in the draw go; the k = Inf predicate shared.
6. The crossproduct cache removed: the cache types, budget, lookup, store, prune, statisticsCacheResidentBytes,
   the scratch it alone used, invalidateStatistics and its five chain calls, the test peer hooks
   ([`disableStatisticsCache`](../../tests/cpp/test_peer.hpp), [`statisticsCacheUsedBytes`](../../tests/cpp/test_peer.hpp))
   and the tests that pin the cache ([`testLinearLeafStatisticsCache`](../../tests/cpp/test_model.cpp),
   [`testLinearLeafStatisticsCachePrune`](../../tests/cpp/test_model.cpp), the cache checks in
   [`testLinearLeafWide`](../../tests/cpp/test_model.cpp) and test_sampler.cpp).
   The class comment's "move rollbacks need no cache invalidation" sentence returns to true.
7. tests/cpp, (new) testLinearLeafFactorAtEveryK, rho0 / sigma (k / scale) in {1, 1e-2, ..., 1e-12} and,
   for finiteness alone, {1e-20, 1e-100, 1e-160, 1e-200, 1e-300}, sigma^2 in {1, 0.04}, on: a one-row leaf,
   tied leaves of 24 and 1000 rows (q = 1 and q = 4), a collinear q = 2 leaf, an untied q = 8 leaf of 5
   rows, and untied leaves of q 1 and 16; each with unequal weights and a zero weight in the tied leaf.
   Checks: score and draw finite; every R_jj >= rho0 (1 - 4 eps); ||c||^2 <= z'Wz (1 + 4 eps); the score
   against the closed form (one-row and tied leaves) or a double-double reference (Dekker products through
   std::fma, about 60 lines in the test, not long double: on arm64 macOS long double is double, checked
   with sizeof and LDBL_MANT_DIG), to tolerances the builder sets from its runs and states as a bound in
   eps sqrt(Sum w |x|^2) / rho0 (the probe's: 1e-12 absolute for the one-row leaf at every k listed, 1e-300
   included, and for untied full-rank leaves; for tied leaves 1e-6 at k / scale >= 1e-12 up to 24 rows,
   1e-3 up to 1000).
8. tests/cpp, (new) testLinearLeafOneRowPosterior: for a one-row leaf, the factor against its closed form
   (R_11 = sqrt(w + rho0^2), R_12 = w u / R_11, R_22 = rho0 sqrt(1 + w u^2 / (w + rho0^2))), the draw at
   seeded normals against mean + sigma R^-1 eps with the closed-form mean w z x / (w |x|^2 + rho0^2), at
   k / scale 1 to 1e-12 and 1e-300; and the zero-weight leaf scoring exactly 0.
9. tests/cpp: the k = Inf limit (score 0, draw 0, p normals consumed: the next normal from the leaf's
   generator equals a twin's after p normals), and a NaN k giving a NaN score and draw (if C3 stands).
   The existing pins stay: [`testLinearLeafMarginal`](../../tests/cpp/test_model.cpp) (R references to
   1e-9, q = 0 against the constant leaf), [`testLinearLeafDraw`](../../tests/cpp/test_model.cpp),
   [`testLinearLeafAgainstExpansion`](../../tests/cpp/test_frequency.cpp) (a weighted row against its
   copies within 1e-12 over 300 sweeps: rotating sqrt(w) x once and x w times differ by rounding, as
   accumulating them did; a flipped acceptance there is a finding, not a tolerance to widen).
10. tinytest, [test-linear-leaves.R](../../inst/tinytest/test-linear-leaves.R): the diagnosis's fits made
    finite, at the diagnosis's sizes (n = 80, 5 trees, one chain; scratch/llo-diag/probes/routes-chi.R and
    sweep.R): logistic `linear("xd", k = chi(1.5, 1e-8))` on a 4-level column, 200 draws (main: 15600 of
    16000 non-finite), and logistic at offset 1e9 with `linear("x1", k = chi(1.5, 2))`, 100 draws, seed 1
    (main: 6521 of 8000 non-finite, the first at draw 19), each expecting every train fit finite. Both must
    fail on main; the builder shows it.
11. Docs: [Model](../design/linear-leaves.md#model) and [Engine](../design/linear-leaves.md#engine)
    say the posterior is solved through the Givens QR factor of the stacked system, with the k = Inf limit
    and the band below eps sqrt(Sum w |x|^2) / sigma; [Costs](../design/linear-leaves.md#costs) gives S0's
    numbers; [memory-footprint.md](../design/memory-footprint.md)'s leaf statistics cache row and its
    sections on the member lists are removed or marked as gone, and the model in
    [memory-footprint.R](../../benchmarks/R/memory-footprint.R) loses the cache term, its two linear cells
    re-measured; [block-fusion.md](../design/block-fusion.md)'s two cache cites become `retired:` with prose
    saying the cache is gone.
12. Baselines: re-record the equivalence baseline (current equivalence-5ae9275e.rds) on the reference build:
    expected movers linear, leaffactor and leaffactormixed ([equivalence.R](../../benchmarks/R/equivalence.R)),
    any other mover a finding. bcf-equivalence-38da480c and multinomial-equivalence-80b1c8d4 have no linear
    leaf and stay bitwise. The MANIFEST row: SHIFTING re-record; PARTITION (the other 52 scenarios bitwise
    against 5ae9275e at this tip, and commit 1 bitwise on all 55); ORACLE (P17): an analytic identity
    (R'R = M and R'c = b with a positive diagonal make R' the Cholesky factor and c = L^-1 b, so the score
    and draw are today's functions of the same normals), with testLinearLeafFactorAtEveryK and
    testLinearLeafOneRowPosterior against closed forms and linear-exact.R passing in full. The four seeded
    snapshot files use no linear leaf and stay bitwise; any tinytest literal that moves is re-derived from
    its oracle, not re-pasted.

Under D1 (b): step 6 keeps the cache, storing R from the data rows (ridge rows last, so R is free of k) in
place of U'WU, and step 5 accumulates b and solves forward as today; steps 7 to 9 keep their checks down
to k / scale 1e-12 and drop the bound and the tiny-k finiteness. Under (c): (a) with step 6 keeping the cache
and adding the rotations, ridge rows last.

## Verification

Builder, on its own library (`R CMD INSTALL --preclean -l <lib> .`, buildInfo()$mode checked; reference
build for the baselines and snapshots), each gate's own exit status logged with the sha:

- `cd tests/cpp && make && ./test_bartcore`, plain and with `OPT="-O2 -g -fsanitize=address,undefined"`
  under `ASAN_OPTIONS=detect_container_overflow=0` ([Gate hygiene](README.md#gate-hygiene)).
- The full suite, `tinytest::test_package("dbarts", lib.loc = <lib>)`, default ncpu, one process.
- `Rscript benchmarks/R/equivalence.R compare <baseline> --bitwise --strict-coverage` at commit 1 against
  5ae9275e (55 identical), at commit 2 against 5ae9275e (52 identical, three moved), then the z-mode compare
  (no flag) passing, then record, and the new file reproducing 55 of 55 bitwise; the bcf and multinomial
  compares bitwise. Count the per-scenario lines, not the summary.
- `Rscript benchmarks/R/linear-exact.R` (full, not quick) and `Rscript benchmarks/R/frequency-exact.R`
  (its linear arm): pass. No small-k arm is added to linear-exact.R (call C7).
- The four test-reproducibility files on the reference build: 0 failed, unchanged.
- The cheap chain: `lintr::lint_package()`, `air format --check .`, tools/check-rc-codoc.R,
  tools/check-win-drift.R, tools/check-doc-freshness.R, and
  `Rscript benchmarks/R/mutation-battery.R verify-anchors` (src changes).
- Timing: S0's bench at the tip on the x86 box and constant-linear-leaf-covariates.R, extended to q = 1 and
  2, main against the tip in alternating rounds, per-round minima; stated in the report against D1's
  estimate.

Reviewer: audits the logs ([Reviewer checklist](README.md#reviewer-checklist)), reruns test_model.cpp,
test_frequency.cpp, test-linear-leaves.R and these mutants, each of which must fail something (touch the
file after reverting):

| mutant | expected to fail |
|---|---|
| M1 choleskyDecompose of U'WU + ridge I restored in the score and draw | step 7 (NaN at 1e-8), step 10 |
| M2 b accumulated and solved forward, z not rotated (route (b) with no cache) | step 7, the one-row leaf's closed form from 1e-12 down (1e-10 at 1e-12, Inf at 1e-200 in the probe) |
| M3 plain sqrt(x^2 + y^2) in the norm | step 7 finiteness at 1e-200, step 8 at 1e-300 |
| M4 the row's update written a_m = c a_m + s t (the rotation's second row negated) | testLinearLeafMarginal, step 7 |
| M5 the ridge rows dropped (R starts at 0) | step 7 (NaN or -Inf at a one-row leaf) |
| M6 the draw keeps the forward solve (R^-1 R'^-1 (c + sigma eps)) | step 8's mean, testLinearLeafDraw |
| M7 the k = Inf branch consumes no normals | step 9's consumption pin |
| M8 the predicate written !(rho0 <= DBL_MAX) (a NaN k takes the limit) | step 9's NaN check (if C3 stands) |
| M9 sqrt(w) applied to x but w to z | testLinearLeafMarginal, linear-exact.R |
| M10 the prior term computed as 0.5 p log(ridge) | step 8's exact 0 at zero weight |
| T1, T2 the gp switch moved up and down 100-fold | testGPLeafNoiseFormSwitch |
| T3 the switch on s^2 without (1 + nugget) | not owed: equivalent in effect, as the gp review accepted |

Landing: the per-push workflows dispatched on the branch tip, sanitizers.yaml and equivalence.yaml included
([Landing](README.md#landing)); valgrind.yaml with run=full, since the slice changes what the leaf owns.

## What the plan leaves out

- The k = 0 limit of the linear leaf. A fixed k of 0 is refused in R (`normal()`: "'k' must be a positive
  scalar", checked on main); k = 0 arrives only from a drawn or restored k. There the score's limit is -Inf
  for any leaf with positive weight, and the draw has a limit only where the leaf's design has full rank.
  The square-root factor gives -Inf or NaN as main does; non-finite-sweep-check stops such a fit.
- Exactness below about eps sqrt(Sum w |x|^2) / sigma for tied leaves: no double-precision method gives
  it; (a) gives the exact posterior of rounding-perturbed data there.
- Faster rotations (square-root-free Givens after Gentleman 1973; interleaved partial factors) and any
  cache under (a): follow-ups after S0's numbers, if the maintainer wants them.
- The gp leaf's choleskyDecompose callers, and the gp k statistic as ||L^-1 f||^2 (not owed, per
  non-finite-sweep-check's close-out note).
- NEWS: none (linear and gp leaves are new in 1.0-0).

## Calls made in planning

Each with its alternative; D1 is the maintainer's and is not repeated here.

1. C1. The ridge rows go first, so R starts at rho0 I and the pass is one loop with no p^3 step, and a
   zero-weight leaf scores exactly 0. Alternative: ridge rows last, which keeps R free of k for a cache and
   is what (b) and (c) need; same accuracy in the probe.
2. C2. The norm is sqrt(x^2 + y^2) where the sum is a normal finite double and std::hypot otherwise, per
   the paper's page 508 caution; it gives the plain form's value bit for bit wherever the sum is a normal
   finite double. Alternatives:
   std::hypot always (1.2 to 1.45 times the per-leaf cost), or the plain form (NaN once rho0 is below about
   1e-154, which only an absurd prior reaches; non-finite-sweep-check would stop it).
3. C3. One predicate, rho0 infinite, for the score's and the draw's k = Inf limit; a NaN k propagates, as
   priorIsVague leaves it, so non-finite-sweep-check sees it. Today the score maps a NaN k to the limit 0
   (`!(ridge <= DBL_MAX)`) while the draw propagates it. Alternative: keep today's predicate on the ridge,
   which also keeps exact zeros in the band from k / scale 1e154 to Inf.
4. C4. The guard returning 0 where the leaf's total weight is 0 is removed, the factor giving exactly 0.
   Alternative: keep it as a shortcut.
5. C5. The rotation is a free function beside the dense primitives, tested directly, the linear leaf's own;
   choleskyDecompose stays for the gp leaf. Alternative: a private member of LinearGaussianLeaf, reached
   through the test peer.
6. C6. The tests/cpp reference is closed forms plus double-double, not long double, which is double on
   arm64 macOS where the reference build runs. Alternative: long double where it is wider, skipped on arm64
   (no check on the reference build).
7. C7. No small-k arm in linear-exact.R: at k / scale near 1e-8 each extra leaf costs about
   2 log(k / scale), about -37, against a data gain near 28 over the gate's 40 rows (our arithmetic, not
   run), so the exact posterior sits on the smallest trees and the arm would be a weak test; the small-k
   accuracy lives in tests/cpp against closed forms. Alternative: add the arm with an R reference by qr() of the stacked system.
8. C8. The gp switch is pinned twice: the predicate at the boundary and the draw on each side bitwise
   against both forms with a non-vacuity check. Alternative: the predicate alone, which a mutant that
   bypasses it in the draw survives.
9. C9. z - e0 gets its own scratch vector (numObs doubles, reused across calls). Alternative: keep the
   reuse with its comment, as the review allowed.
10. C10. One engine slice with two commits (gp neutral, then linear), plus the measurement slice S0 ahead of D1.
    Alternative: build (a) first and time it at fit level before asking, which spends an engine build on a
    route D1 may not take.
11. C11. Under (a) the crossproduct cache is removed outright, with its hooks, tests and doc rows, rather
    than left unused. Alternative: keep it for a later (c), which leaves dead code.
