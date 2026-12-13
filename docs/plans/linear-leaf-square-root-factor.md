# linear-leaf-square-root-factor: the linear leaf factors its ridge regression by an orthogonal QR at every k

Status: PLANNED 2026-12-13 on main 71b7a2fa0, for board item linear-leaf-large-offset (dec-B928 option (e),
dec-A549 call 7); revised the same day from the blind critique (scratch/llo-crit/report.md). Decision-gated:
D1 ([Decision](#decision)) (which factor, at what fit time) is the maintainer's, with S0's measured numbers.
The build waits for k-infinite-draw (dec-B927) to land; this plan is written against main and the builder
rebases onto main once that branch is in.

agent: S0, one builder with access to the x86 box and one sonnet reviewer (the gate-only tier; the
coordinator's call, the alternative being S0 kept in scratch). S1, one opus implementer and one opus reviewer
who runs the mutants under [Verification](#verification).
rng: SHIFTING for linear leaves under D1 (a), (b), (c) and (e) (every linear-leaf draw moves by rounding; the
posterior does not); under (d) only leaves below the switch move. NEUTRAL for everything else, the gp commit
included. Linear leaves are new in 1.0-0, so nothing shipped is owed bitwise.
window: after k-infinite-draw lands (both edit src/bartcore/model.hpp); before non-finite-sweep-check, whose
NaN rule this slice must not pre-empt (call C3).
budget: S0 about 300 lines (a kernel bench under benchmarks/kernels, no package code). S1 under D1 (e) about
150 engine lines added and 200 removed (the crossproduct cache goes), 30 gp lines, 350 test lines, 70 doc
lines, one baseline file.

## Goal

A linear leaf's score and posterior draw are finite at every k > 0, and right to rounding wherever double
precision can tell the ridge from the data, the band below k / scale of about 1e-8 included, where today a
leaf whose covariate has no spread takes the square root of a negative pivot and its NaN spreads through the
chain. Below about eps sqrt(Sum w |x|^2) / sigma a rank-deficient leaf (tied values, collinear columns) is
finite but not exact; its error there is measured, not derived (about 2 nats at k / scale 1e-16 and 194 at
1e-100 for 24 tied rows). The factor is the QR factor of the weighted, ridge-augmented design with the
response carried as a column, built by orthogonal transforms, so every pivot is the root of a sum of squares
that includes the ridge. The gp leaf's draw loses its two C++ nits and gains a tests/cpp pin on its switch.

## Context

- The defect (diagnosis, scratch/llo-diag/report.md, run on main 1215a750f): in
  [`choleskyDecompose`](../../src/bartcore/model.hpp), called from
  [`LinearGaussianLeaf::logIntegratedLikelihoodForNode`](../../src/bartcore/model.hpp) and
  [`LinearGaussianLeaf::drawFromPosteriorForNode`](../../src/bartcore/model.hpp), the second pivot of
  U'WU + ridge I is Sum w u^2 + ridge - L21^2, whose true value is about the ridge while the rounding of
  Sum w u^2 is larger once k / scale is below about 1e-8. Reached by a leaf of one row or of tied covariate
  values: logistic `linear("xd", k = chi(1.5, 1e-8))` on a 4-level column gave 15600 of 16000 non-finite
  train fits; a gaussian fit at chi(1.5, 1e-10) gives NaN scores, so moves are silently rejected; a logistic
  fit at an offset of 1e8 or more drives k into the band. Above the NaN band the pivot is partly wrong
  (about 6% at k near 1e-7). The message the maintainer ruled on (scratch/kend-unwind/message.md) said no
  ordinary fit comes within seven orders of magnitude of the band.
- The rule: dec-B928 (e), "a square-root (Givens QR) factor at every k (dec-A549 call 7), with Gill, Golub,
  Murray and Saunders (1974) read first", over the diagnoser's fallback (the stable path only where a pivot
  falls below the ridge). dec-A549 call 7 adds "timed against main". The fit-time cost was not shown when he
  ruled: the message listed only that linear draws move by rounding. The paper is read: all 31 pages
  (scratch/papers/gill_golub-1974.pdf).
- The gp leaf's house pattern at small k (dec-A548): one predicate for score and draw
  ([`GPGaussianLeaf::priorIsVague`](../../src/bartcore/model.hpp)), the draw in a form that does not cancel
  ([`GPGaussianLeaf::drawByMatheronsRule`](../../src/bartcore/model.hpp)), a switch between two forms pinned
  in tests, a NaN k left NaN, published sources only.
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

- The Givens matrix, eq. (4), section 2.1: rho^2 = z1^2 + z2^2, c = z1 / rho, s = z2 / rho. The plan takes
  rho >= 0, so every diagonal of R is positive and R' is the Cholesky factor the code holds today.
- The Householder matrix, eq. (6), page 507: P = I + tau^-1 u u', u = z + rho e1, rho = sign(z1) ||z||_2,
  Pz = -rho e1, which reduces a column in one step.
- Page 508: "it may be advisable ... to modify the computation of rho to avoid underflow difficulties"
  (call C2).
- Section 5.1, pages 529-531: adding a row to A with QA = [R; 0] by Givens matrices without Q ("adding a row
  to A is simple because Q was not required in any case"). Route (a) is exactly this, one row at a time.
- Section 5.2, eq. (26), page 532: adding a column a, the new column is carried through Q, Q[A : a] =
  [R u; 0 v], and gamma^2 = ||a||^2 - ||u||^2. With a = W^1/2 z this is the response carried as a column:
  c = u, and ||c||^2 <= z'Wz follows from gamma^2 >= 0. The same page warns that finding u from R'u = A'a
  instead "could cause this method to fail ... if the new column a is nearly dependent" and is "numerically
  less satisfactory than the previous method where Q was available": route (b)'s failure, stated there.
- Section 3, Method C3, pages 520-521, and page 519 on Algorithm C2: a pivot "computed as a sum of squares
  ... can never become negative", where the classical form can lose positivity near singularity.
- Page 532: building R by forming A'A and its Cholesky factor "is numerically less satisfactory than
  computing R using orthogonal matrices": the paper's own statement of the defect.

Ours, with no published source read here: the ridge as p rows rho0 I stacked on the data; their order (first
for Givens, last for Householder), chosen by measurement; the argument that R_jj >= rho0 survives rounding
under Householder with the ridge rows last ([Design](#design)); the per-coordinate prior term; the error
sizes below (measured, not derived); the k = Inf limit; and route (d)'s switch statistic and its constant.
Golub (1965), the standard Householder least-squares paper, and Higham (2002) are not read; no claim here
rests on them (Golub, "Numerical methods for solving linear least squares problems", Numer. Math. 7 (1965)
206-216, doi:10.1007/BF01436075, would be scratch/papers/golub-1965.pdf). Wilkinson (1965) and West (1979)
are not read either. Nothing here is a new sampling construction: the draw is the present Gaussian draw
through a factor of the precision, so no proof note is owed.

## Design

Notation as in the code: p = q + 1 coefficients, row i of the leaf's design x_i = (1, u_i), weight w_i,
response z_i (the partial residual), sigma^2 the residual variance, tau = (k / scale)^2,
ridge = tau sigma^2, M = U'WU + ridge I, b = U'Wz. Write rho0 = (k / scale) sigma, the square root of the
ridge, computed directly (not as sqrt(ridge), which underflows first).

Every route but (d) factors the stacked system

    [ W^1/2 U    | W^1/2 z ]
    [ rho0 I     | 0       ]

into R (p x p upper triangular, positive diagonal) and c (the first p entries of the transformed response
column). In exact arithmetic R'R = M and R'c = b, so R' is the Cholesky factor of M (unique with a positive
diagonal) and c = R'^-1 b: exactly the L and v = L^-1 b the code computes today. Score and draw are the same
functions of the same normals; only rounding moves.

- Score: Sum_j (log rho0 - log R_jj) + 0.5 ||c||^2 / sigma^2, today's formula with log det and the quadratic
  form read off (R, c). The prior term enters per coordinate, so where R_jj equals rho0 (a leaf whose rows
  all have zero weight) each term is exactly 0 and the leaf scores 0 with no special case (call C4).
- Draw: (b0, b) = R^-1 (c + sigma eps), eps the p standard normals in coordinate order as today; the forward
  solve goes (c is v). Mean R^-1 c = M^-1 b, covariance sigma^2 M^-1.
- R_jj >= rho0 to one rounding, so no pivot is negative, zero or NaN while rho0 is a positive double, and
  ||c||^2 <= z'Wz up to rounding of order n p eps (eq. (26)), so the quadratic form is bounded whatever the
  conditioning.
- The norm is guarded (call C2): where a sum of squares is not a normal, finite double, it is recomputed
  scaled (std::hypot for a pair under (a), the column scaled by its largest entry under (e)).
- The k = Inf limit: where rho0 is infinite, the score is 0 and the draw writes 0 after consuming the p
  normals a finite k consumes, as today. One predicate serves both; a NaN k propagates (call C3). Between
  k / scale of about 1e154 (where today the ridge overflows to Inf) and Inf the factor now runs and draws the
  posterior's tiny values in place of today's exact 0; the score stays 0 to rounding.
- Empty leaves keep their early return in the draw (no normals consumed, pinned by
  [`testLinearLeafDraw`](../../tests/cpp/test_model.cpp)).

The factor under (e), Householder (recommended): the leaf's members are gathered, in member order, into a
column-major scratch of n + p rows and p + 1 columns (sqrt(w_i) x_i and sqrt(w_i) z_i), with the ridge rows
last. For j = 0, ..., p - 1: the column's sum of squares over rows j to n + p - 1 (two accumulators), its
root alpha = -sign(a_jj) sqrt(s), the reflector of eq. (6) applied to columns j + 1 to p (the response column
included), R_jj = alpha. Then each row j with R_jj < 0 has row j of R and c_j negated (exact), so R' is the
Cholesky factor and the draw maps the normals as today. Ridge row n + j of column j stays exactly rho0 until
step j, since every earlier reflector is zero in that row (each column's entry there starts at 0 and only
earlier reflectors, zero there by induction, touch it); so s contains fl(rho0^2) as a term and |R_jj| >= rho0
to one rounding (ours, derived; step 7 checks it). R's column j is contiguous in the scratch, and it is row j
of a row-major lower L, so the existing [`solveLowerTriangularTransposed`](../../src/bartcore/model.hpp)
reads it after a p (p + 1) / 2 copy (call C13). The scratch holds (n_max + p)(p + 1) doubles per chain,
n_max the training rows: 4.8 MB at 100,000 rows and p = 5, in place of the cache's budget of up to 256 MB
(call C12).

The factor under (a), Givens: R starts at rho0 I (the ridge rows first, call C1), then each member row
(sqrt(w_i) x_i, sqrt(w_i) z_i) is rotated into (R, c) column by column, each rotation zeroing one entry of
the row. R_jj starts at rho0 and only grows. R is stored upper, row-major, so each rotation runs along a
contiguous row of R (today's L layout would stride by p), and the draw's back substitution reads it directly.

Where it lives: one free function beside the dense primitives (call C5), the linear leaf's own, documented as
overwriting its scratch; [`choleskyDecompose`](../../src/bartcore/model.hpp) stays for the gp leaf, as the
diagnosis asked. Under (a), (b), (c) and (e)
[`LinearGaussianLeaf::accumulateNodeStatistics`](../../src/bartcore/model.hpp) becomes the factor pass and is
renamed for it (say `factorNode`). Under (a) and (e) the crossproduct cache, its budget, prune, test peer
hooks and the chain's five invalidateStatistics calls are removed.

### Accuracy, measured

Standalone probes, clang -O2 as R builds, arm64, sigma = 1, absolute score error. Mine:
scratch/llo-plan/probe/factor2.cpp (closed form: a one-row or tied leaf scores
log rho0 - 0.5 log(W |x|^2 + rho0^2) + 0.5 (Sum w z)^2 |x|^2 / (W |x|^2 + rho0^2)) and factor5.cpp (exact
reductions: a duplicated column against the one-column leaf scaled by sqrt 2; fewer rows than coefficients
against the n x n dual form, well conditioned there). The critique's: scratch/llo-crit/probe/hh3.cpp (rerun
by me, probe/hh3-rerun.log, identical accuracy lines), crit.cpp, hh.cpp, hhtiny.cpp (read, not rerun).

| leaf | k / scale | Cholesky | (b) Givens, b summed | (a) Givens, z rotated | (e) Householder, ridge last |
|---|---|---|---|---|---|
| one row, q = 1 | 1e-8 | 2.5e-2 | 4e-15 | 4e-15 | 0 (hh3) |
| one row, q = 1 | 1e-12 | 8.9 | 1.0e-10 | 0 | 3.6e-15 (hh3) |
| one row, q = 1 | 1e-20 | 27 | 1.0e6 | 0 | not run |
| one row, q = 1 | 1e-160 | not run | 1e286 | 5.7e-14 (4.5e-5 with a plain root) | 4.5e-5 (plain root; guarded not run) |
| one row, q = 1 | 1e-200 to 1e-310 | not run | Inf | 0 (NaN with a plain root) | NaN (plain root; guarded not run) |
| 24 tied rows, q = 1 | 1e-12 | NaN | 2.2e-7 | 2.6e-7 | 9.6e-9 (hh3, other data; (a) 1.0e-8 there) |
| 24 tied rows, q = 1 | 1e-16 | NaN | 1.9 | 2.0 | not run |
| 24 tied rows, q = 1 | 1e-100 / 1e-300 | not run | not run | 194 / 655 | 193 / 653 (hhtiny) |
| 1000 tied rows, q = 1 | 1e-12 | 13 | 1.1e-4 | 9.1e-5 | 2.1e-6 (hh3; (a) 4.6e-5 there) |
| 1000 tied rows, q = 4 | 1e-12 | NaN | 2.2e-4 | 2.1e-4 | 1.4e-4 (hh3; (a) 9.4e-4 there) |
| 10000 tied rows, q = 1 | 1e-12 | 15 | 6.5e-3 | 1.9e-2 | 7.8e-3 (factor6, other data) |
| duplicated column, q = 2, 50 rows | 1e-8 / 1e-12 | 0.90 / 10 | not run | 2.1e-14 / 7.8e-7 | 0 / 5.6e-8 |
| 5 rows, q = 8 | 1e-8 to 1e-16 | NaN | not run | 0 | 0 |
| 200 untied rows, q = 16 | 0.5 | - | - | (a) and (e) agree to 7.1e-15 | |

The one-row leaf under (a) with the guarded root is exact to rounding down to rho0 of about 1e-310; below the
smallest normal double rho0 itself is subnormal and the error grows (2.1e-9 at 1e-315, 2.0e-4 at 1e-320,
crit.log section 1). A plain root gives a finite, wrong score from rho0 of about 1e-154, where rho0^2
becomes subnormal (4.5e-5 at 1e-160), and NaN by 1e-200. Householder with the ridge rows first is far less
accurate (1.1e-5 at a one-row leaf at 1e-12, hh.log), so row order matters; a chunked Householder whose ridge
rows enter in a separate last step loses the one-row accuracy too (5.7e-10 at 1e-12, factor6.log).

Both orthogonal routes end the NaN band and agree with the references down to about k / scale 1e-12. Below
about eps sqrt(Sum w |x|^2) / sigma (about 1e-14 for a thousand tied rows) a rank-deficient leaf of two or
more rows is not exact under any route here: the transforms leave a pivot of rounding size where the exact
one is rho0. Under (a) and (e) the score stays finite with the quadratic form bounded, and the measured error
grows about as log(1 / k); under (b) the quadratic form takes the rounding of b in the leaf's null direction
divided by the ridge and grows as 1 / k^2 to +Inf (a move to such a tree always accepted), and by the same
analysis (ours, not run) the draw's mean in that direction grows alike and leaks into training fits at about
eps times its size, finite values the per-sweep check cannot see. That band needs a k prior scale or offset
about a million times past the one the diagnosis found. For exact ties, centering the covariate on one
member makes the tied column exactly zero and could give the exact result; it would be our own construction
(the prior is not invariant under the shift) and need a proof note, and it is not in this plan.

### Cost, measured and estimated

Nanoseconds per leaf call (statistics, factor, forward solve or its replacement), arm64, single thread,
k / scale 0.5. "Hit" is today's path when the leaf's U'WU is cached (32 rows or more, members unchanged).
The (e) column is from the critique's hh3.cpp, rerun by me minutes after my own runs (its miss column
agrees with mine within 3%); the p = 2, one-row cell and the 10000-row cell from factor6.log.

| p | rows | today, miss | today, hit | (b) hit | (a) | (e) | (a) / miss | (e) / miss | (e) / hit |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 25 | 19 | 31 | 30 | 42 | 1.2 | 1.6 | 2.2 |
| 2 | 8 | 61 | 40 | 46 | 151 | 62 | 2.5 | 1.0 | 1.6 |
| 2 | 64 | 399 | 309 | 331 | 1122 | 292 | 2.8 | 0.73 | 0.94 |
| 2 | 512 | 3289 | 2646 | 2654 | 8554 | 2293 | 2.6 | 0.70 | 0.87 |
| 2 | 4096 | 26366 | not run | not run | 68898 | 18181 | 2.6 | 0.69 | - |
| 5 | 64 | 1012 | 559 | 675 | 2991 | 915 | 3.0 | 0.90 | 1.6 |
| 5 | 512 | 7131 | 4081 | 4169 | 23868 | 7775 | 3.3 | 1.09 | 1.9 |
| 9 | 64 | 1758 | 407 | 835 | 7297 | 2214 | 4.2 | 1.26 | 5.4 |
| 9 | 512 | 12863 | 2100 | 2515 | 57955 | 19602 | 4.5 | 1.52 | 9.3 |
| 17 | 64 | 4004 | 889 | 2695 | 16852 | not run | 4.2 | - | - |

At p = 9 and 4096 rows (e) is 1.63 times the miss. The guarded root adds a compare per column under (e) and
per rotation under (a); std::hypot on every rotation would add 1.2 to 1.45 times. On main
(scratch/libs/llo-main, read only), a gaussian fit of n = 2000, 75 trees, 500 sweeps takes 0.16 s with
constant leaves, 1.20 s with one linear covariate and 2.68 s with four: the leaf pass dominates, as
linear-leaf-reuse measured. A fit's ratio lies between the miss and hit ratios, weighted by the share of leaf
calls that hit, which no run here measured. Estimates from the table, not measured: under (e) a fit at q = 1
is about 0.75 to 1.1 times today's, at q = 4 about 1 to 1.9 times, at q = 8 about 1.3 to 9 times (the hit
path at p = 9 is cheap: U'WU cached, only b summed); under (a) 3 to 4 times at q = 1 and 4 to 6 at q = 4. S0
measures the hit share and replaces these with x86 and arm64 numbers.

## Decision

D1, for the maintainer: which factor, at what fit time. Five routes:

- (a) Givens, the response rotated with the design, no cache. Code: the row-addition function, the cache
  removed (about 200 engine lines out). Accuracy: as in the table; finite at every k > 0, the quadratic form
  bounded. Cost: 2.5 to 3.3 times today's miss per leaf at p up to 5 and 4.2 to 4.5 at p = 9, measured; a fit
  3 to 4 times slower at q = 1 (estimate).
- (b) Givens on the design only, its R cached across sweeps as U'WU is now, the response summed and solved
  forward as today. Code: the cache kept, holding R from the data rows (ridge rows last, so R is free of k).
  Accuracy: as (a) down to about k / scale 1e-12, then unbounded (1e6 at 1e-20, Inf at 1e-200 on a one-row
  leaf), the failure the paper names on page 532. Cost: hits 1.0 to 1.2 times today's at p up to 5, 2 times at
  p = 9 (measured); misses about (a)'s; a fit 1.3 to 2.5 times (estimate).
- (c) (a) with the cache keeping each leaf's data rotations (2p numbers a row) so a hit replays them on z.
  Code: the most of the five. Accuracy: (a)'s. Cost: hits an estimated 1.5 to 3 times today's, cache memory
  from 4 bytes a member to 4 + 16p. Not measured.
- (d) the conditioned switch, after the gp leaf's pattern: today's Cholesky (and cache) where
  theta = ridge / max_a M_aa is at least a constant theta*, and the square-root factor of (e) or (a) below.
  theta costs one division from M's diagonal, which a hit already holds. Accuracy: the Cholesky's score
  error stayed at or below 8.2 eps / theta over 92 tied and generic leaves (q up to 8, n up to 10,000; the
  critique's crit.log section 3, re-read by me), so theta* = 25 eps / 1e-9, about 5.6e-6, would keep it under
  1e-9 nats on those leaves; a rigorous bound would come from the Cholesky's backward error (Higham 2002,
  Thm 10.3, unread) and carries a factor near n eps, which would send large leaves of ordinary fits to the slow
  path (the critique's estimate, not run). Below theta*, the chosen route's accuracy. Code: two paths, the
  predicate, and two-sided pins on the switch as testGPLeafNoiseFormSwitch pins the gp one. Cost: none at
  ordinary k, and ordinary draws stay bitwise, so the equivalence baseline moves only where a scenario's leaves
  cross theta*; how many leaves of ordinary fits sit below theta* is not measured (S0 measures it). What it
  asks of the ruling's words: dec-B928 and dec-A549 call 7 chose the square-root factor "at every k" over a
  fallback "only where a pivot falls below the ridge"; (d) is a fallback with a different predicate and a
  stated error bound, so choosing it reverses "at every k". The plan's first draft ruled (d) out with a
  constraint of its own ("no threshold on k or on a pivot"); that constraint is withdrawn, as no ruling states
  it (dec-B928's "no threshold" is said of the per-sweep check).
- (e) Householder, the ridge rows last, the response as a column, no cache. Code: about the size of (a), the
  cache removed; a scratch of (n_max + p)(p + 1) doubles per chain. Accuracy: as (a) or better on every leaf
  measured (the table). Cost: 0.69 to 1.09 times today's miss per leaf at p up to 5 from 8 rows up (1.6 at one
  row), 1.26 to 1.63 at p = 9, measured; against a hit, 0.87 to 1.9 at p up to 5 and 5.4 to 9.3 at p = 9. A fit
  0.75 to 1.1 times today's at q = 1 and 1 to 1.9 at q = 4 (estimates).

Recommendation (e): it is a square-root factor at every k, by an orthogonal transform the paper gives
(eq. (6)) with the response carried as eq. (26) carries a column, as accurate as (a), at about today's cost
for q up to 4, and with the least code (the cache goes). What would change it: if "(Givens QR)" in dec-B928
fixes the transform, then (a), at the cost above; if S0 puts (e)'s fit-level ratio at q of 4 or more well
above 1.5 on x86, the maintainer may weigh (d) with (e) below the switch, which reverses "at every k".

Open question for the maintainer: does "(Givens QR)" in dec-B928 fix the elementary transform, or name the
paper's example of a square-root factor? My reading is the latter (the ruling's reasons are the square root
and the paper, and the paper gives both transforms), but it is his call. D1 goes to him with S0's measured
numbers, since the speed cost was not shown when he ruled.

## Constraints

- dbarts.h unchanged; no R surface, help or NEWS change (linear leaves are new in 1.0-0).
- choleskyDecompose and every gp path unchanged in value; the gp commit is bitwise on all scenarios.
- Constant, monotone, gp and variance leaves draw bitwise as before.
- Same normals in the same order for every linear-leaf draw (p per non-empty leaf, none for an empty one,
  p at k = Inf).
- Out of scope: [What the plan leaves out](#what-the-plan-leaves-out).

## Slices

### S0: the kernel bench, x86 and arm64 (gate-only tier)

benchmarks/kernels/linear_leaf_factor.cpp, built by the kernels Makefile, grown from the probes
(scratch/llo-plan/probe/factor3.cpp, factor6.cpp; scratch/llo-crit/probe/hh3.cpp): today's miss and hit
paths, (a), (b) hit and miss, (c)'s replay, (d)'s predicate, and (e) over the whole leaf and in chunks with
the ridge rows in the last chunk (call C12), at p in {2, 3, 5, 9, 17} and leaf sizes {1, 8, 32, 64, 512,
4096, 32768}. The same binary prints each route's score error on the accuracy table's leaves, so speed and
accuracy come from one build. Run on the x86 box per benchmarks/README.md, "The x86 leg" (idle
/proc/loadavg first, a private library, the exact sha), and on arm64. Alongside, on a private build that is
not committed, a counter over the three linear equivalence scenarios gives the share of leaf calls that hit
the cache and the distribution of theta, so the fit-level estimates for (b), (d) and (e) rest on measured
shares. The builder states each route's fit-level estimate; D1 goes to the maintainer with them. No package
code and no CI gate; it compiles warning-free under the kernels Makefile. Review: one sonnet reviewer under
the gate-only tier ([Process by risk](README.md#process-by-risk)), who checks that every route is timed on
the same leaves and that the accuracy columns match the probes.

### S1: the factor, and the gp nits and pin (engine tier, changes draws)

Two commits, gp first so the partition is clean. Written for D1 (e); the other routes' differences follow
the steps.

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

Commit 2 (SHIFTING for linear leaves):

4. The factor function and its Doxygen (LLVM house style): the stacked system with the ridge rows last and
   why (measured), the response as a column, the sign normalization, the guarded norm, the R_jj >= rho0
   argument, the ||c||^2 <= z'Wz bound, that it overwrites its scratch; citing Gill et al. (1974) eq. (6)
   and section 5.2, eq. (26), by name.
5. logIntegratedLikelihoodForNode and drawFromPosteriorForNode on (R, c) as in [Design](#design); the
   zero-total-weight guard and the forward solve in the draw go; the k = Inf predicate shared.
6. The crossproduct cache removed: the cache types, budget, lookup, store, prune, statisticsCacheResidentBytes,
   invalidateStatistics and its five chain calls, the test peer hooks
   ([`disableStatisticsCache`](../../tests/cpp/test_peer.hpp), [`statisticsCacheUsedBytes`](../../tests/cpp/test_peer.hpp))
   and the tests that pin the cache ([`testLinearLeafStatisticsCache`](../../tests/cpp/test_model.cpp),
   [`testLinearLeafStatisticsCachePrune`](../../tests/cpp/test_model.cpp), the cache checks in
   [`testLinearLeafWide`](../../tests/cpp/test_model.cpp) and test_sampler.cpp). The class comment's "move
   rollbacks need no cache invalidation" sentence returns to true. With it: `crossproductScratch_` becomes
   the factor scratch, named for it; accumulateNodeStatistics is renamed for the factor pass; the `numChains`
   parameter of `LinearGaussianLeaf::initialize`, which only split the cache budget, goes, with its argument
   at the chain's call; choleskyDecompose's Doxygen ("a ridge ... so there is no failure path") and the
   dense-primitives section comment ("LinearGaussianLeaf's ridge normal equations ...") are rewritten to name
   the gp leaf, their only caller left; mutation-battery poison m15, anchored on the guard and ridge line this
   commit deletes, is retargeted to the score's prior term computed without sigma (keeping its score-side-only
   meaning), and the builder shows linear-exact.R kills it.
7. tests/cpp, (new) testLinearLeafFactorAtEveryK, k / scale in {1, 1e-2, ..., 1e-12} and {1e-20, 1e-100,
   1e-160, 1e-200, 1e-300}, sigma^2 in {1, 0.04}, on: a one-row leaf, tied leaves of 24 and 1000 rows (q = 1
   and q = 4), a leaf with a duplicated column (q = 2), an untied q = 8 leaf of 5 rows, and untied leaves of
   q 1 and 16; each with unequal weights and a zero weight in the tied leaf. Checks: score and draw finite;
   every R_jj >= rho0 (1 - 4 eps); ||c||^2 <= z'Wz (1 + n p eps) (the critique measured excesses of 38 eps
   at n = 10,000, q = 4 and 107 eps at n = 100,000, so a fixed few eps fails); the score against a reference
   accurate at the tested k: the closed form for the one-row and tied leaves at every k listed, 1e-160 and
   1e-300 included; exact reductions for the rank-deficient leaves (the duplicated column against the
   one-column leaf scaled by sqrt 2, which has the same marginal; the 5-row leaf against the 5 x 5 dual form);
   a double-double reference (Dekker products through std::fma, not long double, which is double on arm64
   macOS) only for full-rank leaves whose normal equations it resolves, since a double-double Cholesky of the
   normal equations lost accuracy at the tested k in the first draft's probe. Tolerances are set from the
   builder's runs and stated as a bound in eps sqrt(Sum w |x|^2) / rho0 (the probes': 1e-12 absolute for the
   one-row leaf at every k listed and for untied full-rank leaves; for tied leaves 1e-6 at k / scale >= 1e-12
   up to 24 rows, 1e-3 up to 1000).
8. tests/cpp, (new) testLinearLeafOneRowPosterior, sigma^2 in {1, 0.04}: for a one-row leaf, the factor
   against its closed form (R_11 = sqrt(w + rho0^2), R_12 = w u / R_11, R_22 = rho0 sqrt(1 + w u^2 /
   (w + rho0^2))), the draw at seeded normals against mean + sigma R^-1 eps with the closed-form mean
   w z x / (w |x|^2 + rho0^2), at k / scale 1 to 1e-12, 1e-160 (where a weakened norm guard is finite and
   wrong) and 1e-300; and the zero-weight leaf scoring exactly 0 (under (e) this rests on
   sqrt(fl(rho0^2)) returning rho0 in round-to-nearest binary arithmetic, a property relied on and not proven
   here; if the test shows otherwise, the builder keeps an explicit zero-weight return, call C4's alternative).
9. tests/cpp: the k = Inf limit (score 0, draw 0, p normals consumed: the next normal from the leaf's
   generator equals a twin's after p normals), and a NaN k giving a NaN score and draw (if C3 stands).
   The existing pins stay: [`testLinearLeafMarginal`](../../tests/cpp/test_model.cpp) (R references to
   1e-9, q = 0 against the constant leaf), [`testLinearLeafDraw`](../../tests/cpp/test_model.cpp),
   [`testLinearLeafAgainstExpansion`](../../tests/cpp/test_frequency.cpp) (a weighted row against its
   copies within 1e-12 over 300 sweeps: factoring sqrt(w) x once and x w times differ by rounding, as
   accumulating them did; a flipped acceptance there is a finding, not a tolerance to widen).
10. tinytest, [test-linear-leaves.R](../../inst/tinytest/test-linear-leaves.R): the diagnosis's fits made
    finite, at the diagnosis's sizes (n = 80, 5 trees, one chain; scratch/llo-diag/probes/routes-chi.R and
    sweep.R): logistic `linear("xd", k = chi(1.5, 1e-8))` on a 4-level column, 200 draws (main: 15600 of
    16000 non-finite), and logistic at offset 1e9 with `linear("x1", k = chi(1.5, 2))`, 100 draws, seed 1
    (main: 6521 of 8000 non-finite, the first at draw 19), each expecting every train fit finite. Both must
    fail on main; the builder shows it.
11. Docs: [Model](../design/linear-leaves.md#model) and [Engine](../design/linear-leaves.md#engine)
    say the posterior is solved through the QR factor of the stacked system, with the k = Inf limit and the
    measured behavior below eps sqrt(Sum w |x|^2) / sigma; [Costs](../design/linear-leaves.md#costs) gives
    S0's numbers; [memory-footprint.md](../design/memory-footprint.md)'s leaf statistics cache row and its
    TreeStatisticsCache cite are removed or marked as gone and the factor scratch gains a row, and the model
    in [memory-footprint.R](../../benchmarks/R/memory-footprint.R) follows, its two linear cells
    re-measured; [block-fusion.md](../design/block-fusion.md)'s two cache cites become `retired:` with prose
    saying the cache is gone; [heteroscedastic.md](../design/heteroscedastic.md)'s cite of
    accumulateNodeStatistics follows the rename.
12. Baselines: re-record the equivalence baseline (current equivalence-5ae9275e.rds) on the reference build:
    expected movers linear, leaffactor and leaffactormixed ([equivalence.R](../../benchmarks/R/equivalence.R)),
    any other mover a finding. bcf-equivalence-38da480c and multinomial-equivalence-80b1c8d4 have no linear
    leaf and stay bitwise. The MANIFEST row: SHIFTING re-record; PARTITION (the other 52 scenarios bitwise
    against 5ae9275e at this tip, and commit 1 bitwise on all 55); ORACLE (P17): an analytic identity
    (R'R = M and R'c = b with a positive diagonal make R' the Cholesky factor and c = L^-1 b, so the score
    and draw are today's functions of the same normals), with testLinearLeafFactorAtEveryK and
    testLinearLeafOneRowPosterior against closed forms and exact reductions and linear-exact.R passing in
    full. The four seeded snapshot files use no linear leaf and stay bitwise; any tinytest literal that moves
    is re-derived from its oracle, not re-pasted.

Under D1 (a): step 4's function is the Givens row addition, ridge rows first, R upper row-major; the rest
stands. Under (b): step 6 keeps the cache, storing R from the data rows in place of U'WU, and step 5 sums b
and solves forward as today; steps 7 to 9 keep their checks down to k / scale 1e-12 and drop the bound and
the tiny-k checks. Under (c): (a) with step 6 keeping the cache and adding the rotations, ridge rows last.
Under (d): steps 4 and 5 add the square-root factor beside today's path and the theta predicate shared by
score and draw; step 6 keeps the cache; step 7 adds the switch's two-sided pins (theta at theta* times
(1 -+ 2^-50), and a leaf on each side compared bitwise with both paths, non-vacuity asserted); step 12
re-records only if a scenario's leaves cross theta*, which would make the class SHIFTING there and NEUTRAL
elsewhere.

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
  `Rscript benchmarks/R/mutation-battery.R verify-anchors` (src changes; m15 retargeted in step 6).
- Timing: S0's bench at the tip on the x86 box and constant-linear-leaf-covariates.R, extended to q = 1, 4
  and 8, main against the tip in alternating rounds, per-round minima; stated in the report against D1's
  estimate.

Reviewer: audits the logs ([Reviewer checklist](README.md#reviewer-checklist)), reruns test_model.cpp,
test_frequency.cpp, test-linear-leaves.R and these mutants (written for (e); under (a) M4 becomes the rotation's
second row negated, and M6 is dropped, since ridge order does not change (a)'s accuracy), each of which must fail something (touch the
file after reverting):

| mutant | expected to fail |
|---|---|
| M1 choleskyDecompose of U'WU + ridge I restored in the score and draw | step 7 (NaN at 1e-8), step 10 |
| M2 b summed and solved forward, the response column dropped (route (b) with no cache) | step 7, the one-row leaf's closed form from 1e-12 down (Givens: 1e-10 at 1e-12, Inf at 1e-200) |
| M3 the norm guard removed (a plain root of the column's sum of squares) | step 8 at 1e-160 (4.5e-5 off), step 7 at 1e-200 (NaN) |
| M3b the guard's test weakened to s == 0 only | step 8 at 1e-160 |
| M4 the reflector's 2 / v'v written 1 / v'v | testLinearLeafMarginal, step 7 |
| M5 the ridge rows dropped | step 7 (NaN or -Inf at a one-row leaf) |
| M6 the ridge rows placed first | step 7's one-row closed form at 1e-12 (1.1e-5 off in hh.log against 1e-12) |
| M7 the sign normalization dropped, log taking abs(R_jj) | step 8's draw against the closed form, testLinearLeafDraw |
| M8 the draw keeps the forward solve (R^-1 R'^-1 (c + sigma eps)) | step 8's mean, testLinearLeafDraw |
| M9 the k = Inf branch consumes no normals | step 9's consumption pin |
| M10 the predicate written !(rho0 <= DBL_MAX) (a NaN k takes the limit) | step 9's NaN check (if C3 stands) |
| M11 sqrt(w) applied to x but w to z | testLinearLeafMarginal, linear-exact.R |
| M12 the prior term computed as 0.5 p log(ridge) | step 8 at 1e-300 (the ridge underflows to 0) |
| m15 (retargeted) the prior term without sigma | linear-exact.R (the battery's KILL_EXPECTED) |
| T1, T2 the gp switch moved up and down 100-fold | testGPLeafNoiseFormSwitch |
| T3 the switch on s^2 without (1 + nugget) | not owed: equivalent in effect, as the gp review accepted |

Landing: the per-push workflows dispatched on the branch tip, sanitizers.yaml and equivalence.yaml included
([Landing](README.md#landing)); valgrind.yaml with run=full, since the slice changes what the leaf owns.

## What the plan leaves out

- The k = 0 limit of the linear leaf. A fixed k of 0 is refused in R (`normal()`: "'k' must be a positive
  scalar", checked on main); k = 0 arrives only from a drawn or restored k. There the score's limit is -Inf
  for any leaf with positive weight, and the draw has a limit only where the leaf's design has full rank.
  The square-root factor gives -Inf or NaN as main does; non-finite-sweep-check stops such a fit.
- Exactness below about eps sqrt(Sum w |x|^2) / sigma for rank-deficient leaves. No route here gives it;
  for exact ties, centering on one member might (our own construction, a proof note owed), and nothing
  here helps near-collinear columns. The band needs a prior or offset about a million times past the one
  the diagnosis found.
- Faster forms of the chosen route (square-root-free rotations after Gentleman 1973, unread; interleaved
  partial factors; a blocked Householder) and any cache under (a) or (e): follow-ups after S0's numbers.
- The gp leaf's choleskyDecompose callers, and the gp k statistic as ||L^-1 f||^2 (not owed, per
  non-finite-sweep-check's close-out note).
- NEWS: none (linear and gp leaves are new in 1.0-0).

## Calls made in planning

Each with its alternative; D1 is the maintainer's and is not repeated here.

1. C1. Ridge row order by route: last under (e) (first loses accuracy: 1.1e-5 against 3.6e-15 at a one-row
   leaf at 1e-12, hh.log), first under (a) (R starts at rho0 I, one loop with no p^3 step). Alternative under
   (a): last, which keeps R free of k for a cache, as (b) and (c) need; same accuracy in the probe.
2. C2. The norm is guarded: the plain root where the sum of squares is a normal finite double, a scaled one
   otherwise, per the paper's page 508 caution; bit for bit the plain value wherever the guard passes.
   Alternatives: std::hypot on every rotation under (a) (1.2 to 1.45 times the per-leaf cost), or the plain
   root (a finite, wrong score from rho0 of about 1e-154, 4.5e-5 off at 1e-160, and NaN by 1e-200, which
   only an absurd prior reaches; non-finite-sweep-check would stop the NaN, not the wrong value).
3. C3. One predicate, rho0 infinite, for the score's and the draw's k = Inf limit; a NaN k propagates, as
   priorIsVague leaves it, so non-finite-sweep-check sees it. Today the score maps a NaN k to the limit 0
   (`!(ridge <= DBL_MAX)`) while the draw propagates it. Alternative: keep today's predicate on the ridge,
   which also keeps exact zeros in the band from k / scale 1e154 to Inf.
4. C4. The guard returning 0 where the leaf's total weight is 0 is removed, the per-coordinate prior term
   giving exactly 0. Alternative: keep an explicit zero-weight return.
5. C5. The factor is a free function beside the dense primitives, tested directly, the linear leaf's own;
   choleskyDecompose stays for the gp leaf. Alternative: a private member of LinearGaussianLeaf, reached
   through the test peer.
6. C6. The tests/cpp references are closed forms and exact reductions, with double-double only where it
   resolves the normal equations; not long double, which is double on arm64 macOS where the reference build
   runs. Alternative: a double-double orthogonal factorization as the one general reference (about 100 test
   lines more).
7. C7. No small-k arm in linear-exact.R: at k / scale near 1e-8 each extra leaf costs about
   2 log(k / scale), about -37, against a data gain near 28 over the gate's 40 rows (our arithmetic, not
   run), so the exact posterior sits on the smallest trees and the arm would be a weak test; the small-k
   accuracy lives in tests/cpp against closed forms. Alternative: add the arm with an R reference by qr() of
   the stacked system.
8. C8. The gp switch is pinned twice: the predicate at the boundary and the draw on each side bitwise
   against both forms with a non-vacuity check. Alternative: the predicate alone, which a mutant that
   bypasses it in the draw survives.
9. C9. z - e0 gets its own scratch vector (numObs doubles, reused across calls). Alternative: keep the
   reuse with its comment, as the review allowed.
10. C10. One engine slice with two commits (gp neutral, then linear), plus the measurement slice S0 ahead of
    D1. Alternative: build (e) first and time it at fit level before asking, which spends an engine build on a
    route D1 may not take.
11. C11. Under (a) and (e) the crossproduct cache is removed outright, with its hooks, tests and doc rows,
    rather than left unused. Alternative: keep it for a later (c), which leaves dead code.
12. C12. Under (e) the whole leaf is gathered into one scratch of (n_max + p)(p + 1) doubles per chain.
    Alternative: chunks of a fixed row count with R carried between them, the ridge rows in the last chunk,
    which bounds the scratch whatever n is; a chunked form with the ridge rows in a separate last step lost
    one-row accuracy in factor6.log (5.7e-10 at 1e-12), and S0 times both at 4096 and 32768 rows on x86.
13. C13. Under (e) R's columns are copied (p (p + 1) / 2 doubles) into the row-major lower layout the existing
    solveLowerTriangularTransposed reads. Alternative: a stride argument on the solve, or a column-major
    back substitution of its own.
14. C14. The plan's first draft constrained the factor to "no threshold on k or on a pivot"; this revision
    withdraws it, since no ruling states it, and lays out (d) for the maintainer. Alternative: keep it as the
    plan's reading of "at every k", which hides (d) from him.
