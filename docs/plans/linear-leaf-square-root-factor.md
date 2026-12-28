# linear-leaf-square-root-factor: the linear leaf stays finite and right at every k

Status: S1 (the switch) and S1b (the rounding check) LANDED 2026-12-15 as pull request 100, main 907fd5f0c
(dec-B938, dec-B949, dec-B955), for board item linear-leaf-large-offset (dec-B928 option (e), dec-A549 call 7).
S2, filed as board item linear-leaf-sums-accumulator, is not built: its accumulators lost on x86 to the unrolled loop
of engine-abstractions.md's S3 ([S3. The leaf-covariate count fixed at compile time](engine-abstractions.md#s3-the-leaf-covariate-count-fixed-at-compile-time)). Planned 2026-12-13 on main 71b7a2fa0,
from its blind critique (scratch/llo-crit/report.md) and the measured kernel bench S0 and its review
(scratch/llo-s0/report.md, scratch/llo-s0-review/report.md). D1 ([Decision](#decision)) ruled by the
maintainer 2026-12-13 (dec-B938): route (d), the switch, today's Cholesky path where theta >= theta* and
Householder QR with the gather order below it. k-infinite-draw (dec-B927) has landed (dec-A558).

agent: S0 done (bench on branch llo-s0, 9cd904d70; reviewed SOUND AFTER FIXES, its three fixes taken here).
S1, one opus implementer and one opus reviewer who runs the mutants under [Verification](#verification). S2,
the same pair or a second one, after S1 lands. S1b, the rounding check (dec-B949), built on S1 before it
lands, with its own reviewer.
rng: S1 under D1 (d), as ruled: NEUTRAL on every equivalence scenario (no ordinary leaf crosses the
switch) and on the gp commit; SHIFTING only for linear leaves below the switch, at k / scale of about 1e-3
of today's smallest and below. S2: SHIFTING for every linear-leaf draw (rounding; compiler-dependent).
Linear leaves are new in 1.0-0, so nothing shipped is owed bitwise.
window: after k-infinite-draw lands (both edit src/bartcore/model.hpp); before non-finite-sweep-check, whose
NaN rule this slice must not pre-empt (call C3).
budget: S1 under (d) about 200 engine lines added, none removed (the cache stays), 30 gp lines, 400 test
lines, 60 doc lines, the trimmed bench, no baseline file. S2 about 150 engine lines, 150 test lines, one
baseline file.

## Goal

A linear leaf's score and posterior draw are finite at every k > 0 and right to rounding wherever double
precision can tell the ridge from the data, the band below k / scale of about 1e-8 included, where today a
leaf whose covariate has no spread takes the square root of a negative pivot and its NaN spreads through the
chain. Below about eps sqrt(Sum w |x|^2) / sigma a rank-deficient leaf (tied values, collinear columns) is
finite but not exact under any route measured; its error there is measured, not derived. Ordinary fits keep
today's arithmetic and speed under the ruled route; a second slice makes today's sums faster. The gp
leaf's draw loses its two C++ nits and gains a tests/cpp pin on its switch.

## Context

- The defect (diagnosis, scratch/llo-diag/report.md, run on main 1215a750f): in
  [`choleskyDecompose`](../../src/bartcore/model.hpp), called from
  [`LinearGaussianLeaf::logIntegratedLikelihoodForNode`](../../src/bartcore/model.hpp) and
  [`LinearGaussianLeaf::drawFromPosteriorForNode`](../../src/bartcore/model.hpp), the second pivot of
  U'WU + ridge I is Sum w u^2 + ridge - L21^2, whose true value is about the ridge while the rounding of
  Sum w u^2 is larger once k / scale is below about 1e-8. Reached by a leaf of one row or of tied covariate
  values: logistic `linear("xd", k = chi(1.5, 1e-8))` on a 4-level column gave 15600 of 16000 non-finite
  train fits; a logistic fit at an offset of 1e8 or more drives k into the band. Above the NaN band the pivot
  is partly wrong (about 6% at k near 1e-7).
- The rule: dec-B928 (e). The maintainer's words were "Do your revised recommendation." The option he saw
  (scratch/kend-unwind/message.md, option (a)) said the linear fix makes the leaf "right at every k a double
  can hold" and moves linear draws by rounding; it named no method and no cost. The record's wording, "a
  square-root (Givens QR) factor at every k (dec-A549 call 7), with Gill, Golub, Murray and Saunders (1974)
  read first", is the orchestrator's; dec-A549 call 7 adds "timed against main". The paper is read: all 31
  pages (scratch/papers/gill_golub-1974.pdf).
- S0 measured every route on x86 (i3-14100, g++ 13.3, R's flags) and arm64 (M1 Max, Apple clang 21), per
  leaf and, on x86, at fit level from in-place leaf shares of an instrumented main build (twelve fits:
  Friedman's function, gaussian and logistic, q = 1, 4, 8, n = 2000 and 10,000, bart()'s defaults, one
  chain). Its findings that shape D1: the theta switch put none of 4,783,765 leaf calls below its constant;
  today's own sums, rewritten with register accumulators ("copyfast"), are 3 to 8 times faster per leaf on
  arm64 at p = 2 to 5; Householder's accuracy depends on which row comes first.
- The gp leaf's house pattern at small k (dec-A548): one predicate for score and draw
  (retired: [`GPGaussianLeaf::priorIsVague`](../../src/bartcore/model.hpp)), a switch between two forms
  (retired: [`GPGaussianLeaf::drawByMatheronsRule`](../../src/bartcore/model.hpp)) pinned in tests, a NaN k left NaN.
- The crossproduct cache (retired: [`LinearGaussianLeaf::CachedNodeStatistics`](../../src/bartcore/model.hpp),
  retired: [`LinearGaussianLeaf::lookupCrossproduct`](../../src/bartcore/model.hpp),
  retired: [`LinearGaussianLeaf::storeCrossproduct`](../../src/bartcore/model.hpp)) keeps U'WU per leaf across sweeps;
  S0 measured hits on 43 to 52% of leaf calls in gaussian fits and 12 to 17% in logistic ones, whose cache
  the chain drops each sweep through [`invalidateStatistics`](../../src/bartcore/chain.hpp).
- Board follow-up 2 (gpk0-review items 7 and 8, dec-A548 call 13): s^2 is computed twice; epsScratch_ is
  reused to hold z - e0; mutants T1 and T2 (the noise-form switch moved 100-fold) pass tests/cpp.
- Weights in real fits: a weight of 0 is allowed (`dbartsData` warns unless every weight is 0 or 1, the
  membership form a hurdle fit and bartCause's `weights.rsp` of 0 use), so a weight-0 row can be any member
  of a leaf, the first included; the logistic family's Polya-Gamma weights are positive and fall as about
  1 / |linear predictor|, so an extreme offset (the regime that reaches small k) gives tiny weights mixed
  with ordinary ones; user weights may be any nonnegative values.
- Process: engine tier ([Process by risk](README.md#process-by-risk)); RNG classes as above
  ([RNG classes and their gates](README.md#rng-classes-and-their-gates)).

### What the paper gives, and what is ours

Gill, Golub, Murray and Saunders, "Methods for modifying matrix factorizations", Math. Comp. 28 (1974)
505-535, doi:10.1090/S0025-5718-1974-0343558-6:

- The Givens matrix, eq. (4), section 2.1, and the Householder matrix, eq. (6), page 507 (P = I + tau^-1 u u',
  u = z + rho e1, rho = sign(z1) ||z||_2, Pz = -rho e1).
- Page 508: "it may be advisable ... to modify the computation of rho to avoid underflow difficulties"
  (call C2).
- Section 5.1, pages 529-531: adding a row without Q, by Givens matrices.
- Section 5.2, eq. (26), page 532: a column a carried through Q, Q[A : a] = [R u; 0 v], gamma^2 = ||a||^2 -
  ||u||^2. With a = W^1/2 z this is the response carried as a column, and ||c||^2 <= z'Wz follows. The same
  page warns that finding u from R'u = A'a "could cause this method to fail ... if the new column a is nearly
  dependent": the failure of factoring the design alone and summing b.
- Page 519 (Algorithm C2): a pivot "computed as a sum of squares ... can never become negative". Page 532:
  forming A'A and its Cholesky factor "is numerically less satisfactory than computing R using orthogonal
  matrices": the paper's statement of the defect.

Ours, with no published source read here: the ridge as p rows rho0 I stacked on the data and their place
(last, by measurement); the gather order below the switch (weight-0 rows skipped, the heaviest row first,
from the S0 review's probe); the argument that R_jj >= rho0 survives rounding under Householder with the
ridge rows last; the switch statistic theta and its constant, from measured errors; the error sizes (measured,
not derived); the k = Inf limit. Golub (1965) and Higham (2002) are not read; no claim rests on them (Golub,
Numer. Math. 7 (1965) 206-216, doi:10.1007/BF01436075, would be scratch/papers/golub-1965.pdf). Nothing here
is a new sampling construction: the draw is the present Gaussian draw through a factor of the precision, so
no proof note is owed.

## Design

Notation as in the code: p = q + 1 coefficients, row i of the leaf's design x_i = (1, u_i), weight w_i,
response z_i, sigma^2 the residual variance, ridge = (k / scale)^2 sigma^2, M = U'WU + ridge I, b = U'Wz,
rho0 = (k / scale) sigma computed directly.

The square-root factor of every route but today's: the stacked system

    [ W^1/2 U    | W^1/2 z ]
    [ rho0 I     | 0       ]

factored into R (p x p upper triangular, positive diagonal) and c (the first p entries of the transformed
response column). In exact arithmetic R'R = M and R'c = b, so R' is the Cholesky factor of M and c = R'^-1 b:
exactly the L and v = L^-1 b the code computes today. Score: Sum_j (log rho0 - log R_jj) + 0.5 ||c||^2 /
sigma^2. Draw: R^-1 (c + sigma eps), the same p normals in the same order. R_jj >= rho0 to one rounding and
||c||^2 <= z'Wz up to rounding of order n p eps, so no pivot is negative, zero or NaN and the quadratic form
is bounded whatever the conditioning.

Under D1 (d), as ruled, the leaf takes one of two paths, chosen by one predicate shared by the score
and the draw:

- theta = ridge / max_a M_aa, from M's diagonal (a hit holds U'WU; a miss has just summed it). Where
  theta >= theta* = 5.55e-6, today's path runs unchanged: the cached U'WU, choleskyDecompose, the forward and
  back solves, bitwise today's values. Its score error stayed at or below 8.2 eps / theta over 92 tied and
  generic leaves (the critique's crit.log), so at theta* it is under about 3e-10 nats; theta* is 25 eps / 1e-9
  (call C15).
- Where theta < theta*, the leaf is factored by Householder (eq. (6)): its members are gathered into a
  column-major scratch of n + p rows and p + 1 columns (sqrt(w_i) x_i, sqrt(w_i) z_i), rows of weight 0
  skipped and the row of largest weight first, then the other rows in member order, the ridge rows last.
  For j = 0, ..., p - 1 the column's sum of squares over rows j onward, its root alpha = -sign(a_jj) sqrt(s)
  (scaled where s is not a normal finite double, call C2), the reflector applied to columns j + 1 to p, the
  response column included. Rows with R_jj < 0 have row j of R and c_j negated (exact), so R' is the
  Cholesky factor and the normals map as today. Ridge row n + j of column j stays exactly rho0 until step j
  (every earlier reflector is zero there), so |R_jj| >= rho0 to one rounding (ours, derived; tests check it).
  R's column j is row j of a row-major lower L, so the existing
  [`solveLowerTriangularTransposed`](../../src/bartcore/model.hpp) reads it after a p (p + 1) / 2 copy
  (call C13). The scratch, (n_max + p)(p + 1) doubles per chain, is allocated on the first leaf below the
  switch (call C12).
- The k = Inf limit: where rho0 is infinite, score 0 and draw 0 after consuming p normals, as today; one
  predicate on rho0 for both, and a NaN k propagates (call C3).
- Empty leaves keep their early return; the zero-total-weight guard stays on today's path (call C4).

Where it lives: the Householder factor is one free function beside the dense primitives (call C5), the
linear leaf's own; the switch and its predicate are members of
[`LinearGaussianLeaf`](../../src/bartcore/model.hpp); choleskyDecompose serves both leaves as before.

### Accuracy, measured

S0 (both machines, its accuracy CSVs) with the review's checks, which win where they differ; earlier probes
(scratch/llo-plan/probe/, scratch/llo-crit/probe/) agree where they overlap.

1. Above the rounding band every square-root route scores to rounding: on a one-row leaf with its data row
   first at every k down to 1e-300 and on generic leaves, Givens (a), cached rotations (c), the switch (d),
   Householder (e) and its variants e4, e8, e64, e256 and the cached Householder ec all lie within 64 eps
   of the reference, 252 of 252 checks on each machine. Today's path gives NaN or errors of 0.7 to Inf on
   tied leaves from k / scale 1e-8 down.
2. Below the band, Givens and Householder are the same order; which is smaller depends on the leaf, the
   machine and the summation order (Householder larger on 6 of 25 rank-deficient rows on arm64 and 2 of 25
   on x86; e.g. 1000 tied rows, q = 4, at 1e-12: 1.4e-4 against 9.7e-5). The number of accumulators alone
   moves Householder's error up to 47-fold.
3. With many tied rows Householder is clearly better: 10,000 tied rows, q = 1, at 1e-12: 2.0e-4 (arm64) and
   2.7e-4 (x86), against Givens' 4.3e-2 and 2.3e-2.
4. Row order. A weight-0 or tiny-weight member before the data row makes Householder err (one data row and
   one such row: 9e-10 at 1e-12, 8.3e-2 at 1e-16, 8.4 to 9.3 at 1e-20, hundreds from 1e-100), in Householder
   itself, not the guard. Givens is exact with a weight-0 row first, but degrades once a tiny weight counts
   (weight 1e-4 first: 3e-13, 3e-5 and 4.4 at 1e-12, 1e-16 and 1e-20). Skipping weight-0 rows fixes exact
   zeros only; gathering the heaviest row first made Householder exact to 1e-20 for tiny first weights up to
   1e-16 and better than Givens at weight 1e-4 (the review's probe; not yet run inside the bench).
   Everything in this item is at k / scale 1e-12 and below; at 1e-8 every case is exact.
5. Factoring the design alone and summing b (route (b)) is unbounded below about 1e-12 (5e5 at 1e-20 on a
   one-row leaf on arm64; exact on x86 by luck of rounding), as the paper warns.

What real fits bring: weight-0 rows arise from membership weights and bartCause's `weights.rsp`, and tiny
weights from logistic fits at extreme offsets, the very fits that reach small k. So the row-order weakness is
reachable wherever small k is: under Householder at every leaf (routes e, e4, ec) it needs the gather order
of the switch's path on every leaf; under (d) only leaves below the switch pay the ordering pass, a
compare per member; under Givens (a) exact zeros are harmless and tiny weights degrade it at 1e-16 and below.
Below about eps sqrt(Sum w |x|^2) / sigma no route is exact for rank-deficient leaves. For exact ties,
centering on one member might be (our own construction, a proof note owed); it is not in this plan.

### Cost, measured

Ratios against today's path at its best are the stable ones: today shipped moves 20 to 40% with the binary's
layout (whole cache-line shifts in S0's padded builds understate it; the review measured a 41% gap on one
cell), while copyfast moves 5.6% at its 90th percentile on x86. Fit-level figures are estimates on x86 from
measured per-call times and measured in-place leaf shares (0.59 to 0.88), 1 + share x (route / reference - 1),
not fits of built routes.

Fit time on x86, against today tuned (copyfast, or per call the faster of today, its copy and copyfast) and,
with the layout caveat, against today shipped:

| route | gaussian, vs tuned | gaussian, vs shipped | logistic, vs tuned | logistic, vs shipped |
|---|---|---|---|---|
| (d) switch, today's path above it | about 1.0 | about 1.0 | about 1.0 | about 1.0 |
| ec cached Householder | 1.18 to 1.63 | 1.0 to 1.2 | 1.16 to 1.42 | 1.0 to 1.2 |
| e4 Householder, 4 accumulators | 1.66 to 2.06 | 1.23 to 1.67 | 1.22 to 1.43 | 1.02 to 1.20 |
| (e) Householder | 1.86 to 2.40 | 1.4 to 2.3 | 1.40 to 1.66 | 1.2 to 1.4 |
| (b) cached R, b summed | 2.5 to 3.1 | 1.9 to 2.7 | 2.5 to 3.4 | 2.1 to 2.9 |
| (c) cached rotations | 3.0 to 3.6 | 2.2 to 3.1 | 2.9 to 3.9 | 2.5 to 3.3 |
| (a) Givens | 4.2 to 5.8 | 3.1 to 4.8 | 2.9 to 4.1 | 2.6 to 3.5 |

copyfast itself is 0.73 to 0.95 of today shipped on gaussian fits and 0.75 to 0.98 on logistic ones on x86
(S0's fit table). (d)'s "about 1.0" is today's path plus one division and a compare: S0's bench put it at
0.84 to 0.97 of shipped, which is layout noise, since its arithmetic is identical. (b) and (c) are S0's
ranges, which the review did not widen.

Per leaf, ns of today and ratios, generic leaves (S0 round 2, ranges over three layouts; "today" is shipped):

| machine | mode | p | rows | today ns | copyfast / today | e / copyfast | e4 / copyfast | ec / copyfast | a / copyfast |
|---|---|---|---|---|---|---|---|---|---|
| x86 | miss | 5 | 64 | 689-816 | 0.66-0.84 | 1.79-1.91 | 1.46-1.67 | 1.75-1.90 | 3.8-4.1 |
| x86 | miss | 5 | 512 | 5020-5757 | 0.65-0.79 | 1.46-1.53 | 1.22-1.31 | 1.30-1.38 | 4.3-4.6 |
| x86 | miss | 9 | 64 | 1638-1675 | 1.00-1.03 | 1.59-1.61 | 1.30-1.31 | 1.63-1.64 | 3.1 |
| x86 | miss | 9 | 512 | 11211-12228 | 0.99-1.08 | 1.23-1.25 | 1.02-1.04 | 1.14-1.15 | 3.4-3.5 |
| x86 | hit | 5 | 64 | 259-260 | 0.80-0.81 | 4.9-5.0 | 4.0-4.3 | 2.04-2.13 | 10.5 |
| x86 | hit | 5 | 512 | 1420 | 0.81-0.83 | 4.9-5.1 | 4.1-4.3 | 1.58-1.61 | 14.7-15.1 |
| x86 | hit | 9 | 512 | 2436-3496 | 0.55-0.79 | 7.7 | 6.4 | 1.62-1.66 | 21.4 |
| arm64 | miss | 5 | 64 | 1123-1159 | 0.18 | 4.9-5.0 | 3.7-3.8 | 5.0-5.1 | 14.2-14.6 |
| arm64 | miss | 5 | 512 | 8152-8416 | 0.12 | 9.3-9.5 | 6.1-6.3 | 7.0-7.2 | 21.9-22.1 |
| arm64 | miss | 9 | 512 | 12879-13640 | 0.79-0.84 | 2.15-2.17 | 1.34-1.35 | 1.44-1.48 | 5.2-5.3 |
| arm64 | hit | 5 | 512 | 4978-5164 | 0.15 | 12.3-12.5 | 8.1-8.4 | 2.3-2.4 | 28.5-29.5 |
| arm64 | hit | 9 | 512 | 2222-2248 | 0.41 | 25.3-25.9 | 15.7-16.2 | 3.3-3.4 | 61.5-62.6 |

At a hit, e and e4 pay their only (miss) time. All cells, p 2 to 17 at 1 to 32768 rows, are in
scratch/llo-s0/r2/tables-x86.md, tables-arm64.md and d1-per-leaf.md. No arm64 fit estimates are given: the
leaf share was measured on x86 only.

ec's memory: 4 + 8p bytes per cached member against today's 4, and (p^2 + p) doubles per entry against p^2,
under the same 256 MB budget split across chains. Assuming every row sits in a cached leaf in each of 75
trees, the budget holds at most:

| chains | today | ec, p = 2 | p = 5 | p = 9 | p = 17 |
|---|---|---|---|---|---|
| 1 | 895k rows | 179k | 81k | 47k | 26k |
| 4 (default) | 224k rows | 44.7k | 20.3k | 11.8k | 6.4k |

Past the budget, leaves rescan at ec's miss cost, about e4's.

The switch's reach: theta's smallest value over the twelve fits was 6.7e-4 (gaussian, n = 2000), 1.3e-4
(gaussian, n = 10,000), 2.0e-2 and 4.0e-3 (logistic), against theta* = 5.55e-6. theta falls about as 1 / rows
(S0's extrapolation, not run): at default k a gaussian leaf of about 240,000 rows would cross, and a logistic
leaf of about 7 million; such a leaf takes the Householder path at about 1.2 to 1.9 times today's miss.

## Decision

Ruled 2026-12-13 (dec-B938): route (d), the switch. The maintainer answered "(a)" to the message
(scratch/llo-plan/d1-message.md), whose option (a) is this plan's (d); its (b), (c) and (d) are ec, e4 and
(a) below. The rule revises dec-B928's "(Givens QR) at every k" to the switch; dec-B928's outcome, the leaf
right at every k, stands. theta*'s value and S2's slicing stay the plan's, not ruled. The routes below
stay as the record of what was shown.

D1: how the linear leaf is made right at every k, at what fit time. Seven routes were measured; the four the
message showed are (d), ec, e4 and (a), each standing alone there:

- (d) the switch: today's path where theta >= theta* (every leaf of the twelve ordinary fits), Householder
  with the gather order below. Fit time about today's; ordinary draws bitwise unchanged, so no baseline moves;
  two paths and a pinned switch. Right at every k in the measured sense (within about 3e-10 nats above the
  switch, the square-root factor below). It is not "a square-root factor at every k" in the record's words.
- ec, Householder at every leaf with its reflectors cached: 1.18 to 1.63 times today tuned on gaussian fits,
  1.16 to 1.42 on logistic (1.0 to 1.2 against shipped); 8p bytes more per cached member, so at the default
  four chains the cache covers about 20,000 rows at four linear covariates, past which leaves run at e4's
  cost. Every linear draw moves by rounding.
- e4, Householder at every leaf, no cache: 1.66 to 2.06 times today tuned (gaussian), 1.22 to 1.43
  (logistic); the cache code goes.
- (a) Givens at every leaf, no cache: 4.2 to 5.8 times today tuned (gaussian), 2.9 to 4.1 (logistic).

Measured and not shown as options, being slower than one shown with no gain: (e) plain Householder (slower
than e4, same accuracy), (b) cached R with b summed (slower than ec and unbounded below 1e-12), (c) cached
rotations (slower than ec, Givens' accuracy).

Recommendation (d). By the numbers it costs nothing in ordinary fits, where every leaf sits at least twenty
times above the switch; it leaves ordinary draws bitwise, so the slice's equivalence gate proves the switch
changes nothing it should not; and below the switch, where cost does not matter, it uses the most accurate
measured factor. The gp leaf already works this way (dec-A548). What would change it: if the maintainer
holds that the leaf must use a square-root factor on every leaf whatever the cost, then ec (cheapest, with
its memory limit) or e4 (no cache, simplest of those); if he reads the record's "(Givens QR)" as fixing the
transform, then (a), at four to six times the gaussian fit time.

Questions folded into the message: the record's "(Givens QR)" is the orchestrator's wording, and the option
he approved named no method; the message shows Givens as its own option so he can choose it, and says so.
The speed cost was not shown when he ruled; it is now.

## Constraints

- dbarts.h unchanged; no R surface, help or NEWS change (linear leaves are new in 1.0-0).
- choleskyDecompose and every gp path unchanged in value; the gp commit is bitwise on all scenarios.
- Constant, monotone, gp and variance leaves draw bitwise as before.
- Same normals in the same order for every linear-leaf draw (p per non-empty leaf, none for an empty one,
  p at k = Inf).
- Out of scope: [What the plan leaves out](#what-the-plan-leaves-out).

## Slices

### S0: the kernel bench (done)

benchmarks/kernels/linear_leaf_factor.cpp on branch llo-s0 (9cd904d70), reviewed under the gate-only tier.
It stays there for D1's reproducibility; a trimmed version (today's arms, copyfast, the chosen route and the
accuracy leaves, with the review's row-order leaves added) lands with S1.

### S1: the switch and the factor below it, and the gp nits and pin (engine tier)

Written for D1 (d). Two commits, gp first so the partition is clean.

Commit 1 (NEUTRAL, bitwise on every scenario):

1. drawByMatheronsRule computes the prior variance s^2 (1 + nugget) once and passes it to the vagueness
   test (priorIsVague keeps its meaning and its NaN behavior).
2. z - e0 gets its own named scratch in place of epsScratch_'s second use (call C9).
3. The noise-form switch becomes one named predicate, `takesNoiseForm(priorVariance, minNoise)`, and
   tests/cpp gains (new) testGPLeafNoiseFormSwitch: the predicate at priorVariance = minNoise times
   (1 - 2^-50) and (1 + 2^-50); a draw on each side of the switch compared bitwise with both forms evaluated
   in the test from the same normals, asserting the forms differ there and the draw equals its side's form.
   T1 and T2 must fail it.

Commit 2 (NEUTRAL on every equivalence scenario; SHIFTING for linear leaves below the switch):

4. The Householder factor as a free function, with its Doxygen (LLVM house style): the stacked system, the
   ridge rows last and why (measured), the gather order and why, the response as a column, the sign
   normalization, the guarded norm, the R_jj >= rho0 argument, the ||c||^2 <= z'Wz bound, that it overwrites
   its scratch; citing Gill et al. (1974) eq. (6) and section 5.2, eq. (26), by name.
5. The switch: one predicate on theta, shared by logIntegratedLikelihoodForNode and drawFromPosteriorForNode,
   theta* a named constant with a comment stating its measured basis; the k = Inf predicate shared (call C3).
   The Householder scratch allocated on first use. choleskyDecompose's Doxygen ("a ridge ... so there is no
   failure path") and the dense-primitives comment on the linear leaf's normal equations are rewritten to say
   the linear leaf reaches it only above the switch.
6. tests/cpp, (new) testLinearLeafFactorAtEveryK, on the free function and through the leaf at k below the
   switch: k / scale in {1, 1e-2, ..., 1e-12} and {1e-20, 1e-100, 1e-160, 1e-200, 1e-300}, sigma^2 in
   {1, 0.04}, on a one-row leaf, the one-row leaf with a first member of weight 0, of weight 1e-300 and of
   weight 1e-4, tied leaves of 24, 1000 and 10,000 rows (q = 1 and 4, the tied value near u = -1 as in S0),
   a duplicated-column leaf (q = 2), an untied q = 8 leaf of 5 rows, and untied leaves of q 1 and 16. Checks:
   finite score and draw; every R_jj >= rho0 (1 - 4 eps); ||c||^2 <= z'Wz (1 + n p eps); the score against a
   reference accurate at the tested k: the closed form for one-row and tied leaves at every k listed (1e-160
   included, where a weakened norm guard is finite and wrong), exact reductions for the duplicated column
   (the one-column leaf scaled by sqrt 2) and the 5-row leaf (the 5 x 5 dual form), double-double only for
   full-rank leaves whose normal equations it resolves. Tolerances from the builder's runs, stated in
   eps sqrt(Sum w |x|^2) / rho0 (S0's: 64 eps above the band; for tied leaves 1e-6 at 1e-12 up to 24 rows,
   1e-3 up to 10,000).
7. tests/cpp, (new) testLinearLeafOneRowPosterior, sigma^2 in {1, 0.04}: the factor against its closed form,
   the draw at seeded normals against mean + sigma R^-1 eps with the closed-form mean, at k / scale 1e-8 to
   1e-12, 1e-160 and 1e-300.
8. tests/cpp, (new) testLinearLeafSwitch: the predicate at theta* (1 - 2^-50) and (1 + 2^-50); a leaf on
   each side scored and drawn, compared bitwise with both paths evaluated in the test from the same normals,
   asserting the paths differ there (not vacuous) and the leaf takes its side's path; a leaf far above the
   switch bitwise equal to today's arithmetic.
9. tests/cpp: the k = Inf limit (score 0, draw 0, p normals consumed) and a NaN k giving NaN (if C3 stands).
   The existing pins stay: [`testLinearLeafMarginal`](../../tests/cpp/test_model.cpp),
   [`testLinearLeafDraw`](../../tests/cpp/test_model.cpp), the cache tests, and
   [`testLinearLeafAgainstExpansion`](../../tests/cpp/test_frequency.cpp).
10. tinytest, [test-linear-leaves.R](../../inst/tinytest/test-linear-leaves.R): the diagnosis's fits made
    finite at the diagnosis's sizes (n = 80, 5 trees, one chain): logistic `linear("xd", k = chi(1.5, 1e-8))`
    on a 4-level column, 200 draws (main: 15600 of 16000 non-finite), and logistic at offset 1e9 with
    `linear("x1", k = chi(1.5, 2))`, 100 draws, seed 1 (main: 6521 of 8000 non-finite), each expecting every
    train fit finite. Both must fail on main; the builder shows it.
11. Docs: [Model](../design/linear-leaves.md#model) and [Engine](../design/linear-leaves.md#engine) describe
    the switch, theta*, its measured basis and the factor below it; [Costs](../design/linear-leaves.md#costs)
    gives S0's numbers; [memory-footprint.md](../design/memory-footprint.md) gains the factor scratch, allocated
    only when a leaf crosses the switch.
12. The trimmed bench lands under benchmarks/kernels (S0's call), compiling warning-free.
13. Baselines: none re-recorded. The equivalence compare is bitwise 55 of 55 against equivalence-5ae9275e at
    both commits; any mover is a finding unless the builder shows, by a counter in a private build, that one
    of its leaves crossed the switch. bcf and multinomial bitwise. The MANIFEST gains no row.

Under another D1 answer: ec or e4 replace steps 5 and 8 by the factor on every leaf (ec keeping the cache,
storing reflectors keyed on the member list, the ridge rows folded in by a 2p-row Householder; e4 removing
the cache, its hooks, tests and doc rows, `numChains` in `LinearGaussianLeaf::initialize`, and renaming
`crossproductScratch_` and `accumulateNodeStatistics` for what they then do), every linear draw SHIFTING,
the equivalence baseline re-recorded (movers linear, leaffactor, leaffactormixed; MANIFEST row SHIFTING,
PARTITION the other 52 bitwise, ORACLE the identity R'R = M, R'c = b with the step 6 and 7 tests and
linear-exact.R), and mutation poison m15 (anchored on the zero-weight guard and the ridge line) retargeted to
the score's prior term without sigma. Under (a): the factor is the Givens row addition with the ridge rows
first and R upper row-major, the rest as e4.

### S1b: the rounding check (engine tier, changes draws)

It stops fits that S1 lets finish. Ruled by dec-B949 (option (c) of the S1 review's decision). Below the switch the draw reads its factor's
diagonal: where some R_jj / sqrt(M_jj), the sine of the angle between column j of the stacked system and
the span of the columns before it, is below 256 eps, rounding sets that direction and the prior is weaker
still (`LinearGaussianLeaf::isSetByRounding`). The draw is taken as before and marks the leaf; the chain
clears the marks at each run sweep's start and its sweep check reads them ahead of the values it checks,
throwing NonFiniteSweep with the quantity "linear leaves" (`NonFiniteQuantity::linearLeaves`) and the cause
"k is too small for the linear leaves to be computed accurately", with k and the check's class, fields and
call. The score never marks. A zero column (R_jj = rho0 = sqrt(M_jj)) never qualifies. Draws do not move
for any fit the check does not stop.

The constant, measured against an 800-digit reference over 7252 draws (k / scale 1e-8 to 1e-300, q 1 to
4, sigma^2 1 and 0.04; one row, tied rows, fewer rows than coefficients, collinear, duplicated and
near-collinear columns, a zero column, leaves the rows determine): every draw erring by 0.25 posterior sd
or 0.25 nats had a ratio below 66 eps, every one within 1e-4 a ratio above 1660 eps. 256 lies inside that
window; the draws it leaves running err by at most 0.031 sd or 0.051 nats, and 96 of the 2710 it stops
erred by under 0.01. The error is a continuum (about K eps / ratio, K from 0.26 to 5.9 at the 5th and 95th
percentiles), so a constant separates two tolerances cleanly only when they are about 100-fold apart.

Seen through bart(): its starting trees are drawn from the prior and hold one-row leaves, so a fit at a
fixed k of about 1e-14 or below stops at sweep 1, the S1 review's k = 1e-20 example included; a k prior
whose scale is that small stops at sweep 2; a logistic fit at an offset near 1e14 stops when a tied leaf
is drawn. A sampler started from single-leaf trees runs wherever its leaves are right, at k = 1e-20
included.

Ruled by dec-B955: bart() linear fits at k of about 1e-14 or below stop at sweep 1, as built. The engine
review ran such fits on past the stop (200 rows, 75 trees, 500 burn-in and 500 kept sweeps, 6 seeds): with
a continuous leaf covariate at k 1e-14 and 1e-16 no leaf was marked after sweep 40 and 11 of 12 runs matched
a k = 1e-12 fit, but at 1e-20 5 of 6 runs, unmarked after burn-in, stayed in the tree shapes their start
left (sigma 0.46 to 0.72 against 0.41), and with a 4-value covariate at 1e-16 3 of 6 were marked on every
kept sweep. Alternatives: read the marks only on kept sweeps, which returns those 1e-20 fits without a
word; start linear bart() fits from single-leaf trees, which changes every linear bart() fit's draws.

The message reads, at a fixed k: "the fit stopped at chain 1, sweep 1: k is too small for the linear leaves
to be computed accurately (k = 1e-20, fixed). A very large response or offset, or a very small k (or a very
small scale in k's prior), can cause this." A drawn k drops ", fixed". The tail is the non-finite sweep
check's (its slice S2), shared by every cause. checkSweep reads the linear-leaf marks before it forms the
reported fits and reads them (formReportedFits, firstNonFinite): a mark throws, so nothing is stored that
the forming would have served.

Mutants, each run by the builder (touch the file after reverting):

| mutant | killed by |
|---|---|
| R1 the check never fires (isSetByRounding returns false) | testLinearLeafRoundingCheck; testLinearLeafRounding |
| R2 the Cholesky branch marks every draw | testLinearLeafRoundingCheck (k / scale 1 marks); every linear sampler test stops |
| R3 the constant 25.6 eps | testLinearLeafRoundingCheck (the predicate pin; the one-row leaf at 65 eps) |
| R4 the constant 2560 eps | testLinearLeafRoundingCheck (the predicate pin; the one-row leaf at 1664 eps) |
| R5 the chain reports leafValues | testLinearLeafRounding (quantity and message) |
| R6 the message's cause rewritten | testLinearLeafRounding (the fixed-k and drawn-k messages) |
| R7 the per-sweep clear dropped | testLinearLeafRounding (the rerun at an ordinary k still throws) |
| R8 the score marks too | testLinearLeafRoundingCheck (the score marks nothing); testLinearLeafRounding (k = 1e-10 stops) |
| R9 non-finite values read ahead of the mark | testLinearLeafRounding (the ordering pin) |

The predicate applied on the Cholesky side as well is equivalent, not a mutant: there R_jj >= rho0 and rho0^2 is
at least theta* max M_aa, so the ratio is at least sqrt(theta*), about 1e13 eps. test-linear-leaves.R pins the
same class, quantity, message and call through bart().

### S2: today's sums with register accumulators (engine tier, SHIFTING), not built

Under (d), which keeps today's path for every ordinary leaf: U'WU and U'Wz summed in register accumulators
(S0's copyfast), on the miss path and U'Wz on the hit path. It lands after S1, as its own slice:

- The kernel serves any p: fixed-size accumulators for small p and a blocked loop for the rest, since S0's
  template covers only p in {2, 3, 5, 9, 17} and spills at p = 9 on x86, where it loses to today.
- It moves linear-leaf draws by rounding, and how depends on the compiler's contraction (bitwise with today
  under clang's fp-contract pragma and gcc without FMA; not under gcc with FMA). So it is SHIFTING, its
  U'WU and U'Wz are pinned in tests/cpp against a reference sum to a tolerance in n eps, and the equivalence
  baseline is re-recorded (three linear scenarios; MANIFEST row SHIFTING, PARTITION the other 52 bitwise,
  ORACLE the sums' tolerance pin and linear-exact.R).
- Gates: per-leaf timing on both machines against main at p 2 to 17 (no cell slower than main beyond the
  layout spread), and fit-level timing on x86, main against the tip in alternating rounds.
- Mutants: one accumulator lane dropped; the tail rows (n not a multiple of the lane count) skipped; the
  blocked loop's block boundary off by one.

Why its own slice: inside S1 it would make S1 SHIFTING on every linear scenario, and S1's bitwise equivalence
gate is what shows the switch changes nothing above theta*; and it is a speed change with gates of its own
(timing on both machines) that a numerical fix does not carry. Under ec, e4 or (a) today's sums are removed,
S2 is void, and its accumulator pattern is S1's kernel style.

## Verification

Builder, on its own library (`R CMD INSTALL --preclean -l <lib> .`, buildInfo()$mode checked; the reference
build for baselines and snapshots), each gate's own exit status logged with the sha:

- `cd tests/cpp && make && ./test_bartcore`, plain and with `OPT="-O2 -g -fsanitize=address,undefined"`
  under `ASAN_OPTIONS=detect_container_overflow=0` ([Gate hygiene](README.md#gate-hygiene)).
- The full suite, `tinytest::test_package("dbarts", lib.loc = <lib>)`, default ncpu, one process.
- `Rscript benchmarks/R/equivalence.R compare <baseline> --bitwise --strict-coverage` against 5ae9275e at
  both commits of S1 (55 identical); the bcf and multinomial compares bitwise. Count the per-scenario lines.
- `Rscript benchmarks/R/linear-exact.R` (full) and `Rscript benchmarks/R/frequency-exact.R` (its linear arm):
  pass. No small-k arm is added (call C7).
- The four test-reproducibility files on the reference build: 0 failed, unchanged.
- The cheap chain: `lintr::lint_package()`, `air format --check .`, tools/check-rc-codoc.R,
  tools/check-win-drift.R, tools/check-doc-freshness.R, and
  `Rscript benchmarks/R/mutation-battery.R verify-anchors` (src changes; retarget m15 if commit 2 moves its
  anchor).
- Timing: the trimmed bench at the tip on the x86 box and arm64, and constant-linear-leaf-covariates.R at
  q = 1, 4 and 8, main against the tip in alternating rounds, per-round minima: no fit slower beyond the
  layout spread.

Reviewer: audits the logs ([Reviewer checklist](README.md#reviewer-checklist)), reruns test_model.cpp,
test_frequency.cpp, test-linear-leaves.R and these mutants, each of which must fail something (touch the
file after reverting):

| mutant | expected to fail |
|---|---|
| M1 theta* moved 100-fold up | testLinearLeafSwitch (a leaf above the true switch takes the factor path) |
| M2 theta* moved 100-fold down | testLinearLeafSwitch (the leaf just below the true switch takes today's path) |
| M3 theta from the smallest diagonal of M, not the largest | testLinearLeafSwitch's boundary leaf |
| M4 the draw ignores the predicate (always today's path) | step 6's draw through the leaf (NaN at 1e-8) |
| M5 the norm guard removed | step 7 at 1e-160 (finite and wrong), step 6 at 1e-200 (NaN) |
| M6 the ridge rows placed first | step 6's one-row closed form at 1e-12 |
| M7 the gather order dropped (member order) | step 6's weight-0-first and 1e-300-first leaves at 1e-16 (8e-2 off) |
| M8 weight-0 rows kept, the heaviest-first pass kept | none expected: equivalent (a weight-0 row is all zeros); stated, not owed |
| M9 the sign normalization dropped, log taking abs(R_jj) | step 7's draw against the closed form |
| M10 the reflector's 2 / v'v written 1 / v'v | step 6 against the references |
| M11 sqrt(w) applied to x but w to z in the factor | step 6, step 7 |
| M12 the k = Inf branch consumes no normals | step 9's consumption pin |
| M13 the predicate written !(rho0 <= DBL_MAX) | step 9's NaN check (if C3 stands) |
| T1, T2 the gp switch moved up and down 100-fold | testGPLeafNoiseFormSwitch |
| T3 the gp switch on s^2 without (1 + nugget) | not owed: equivalent in effect, as the gp review accepted |

Landing: the per-push workflows dispatched on the branch tip, sanitizers.yaml and equivalence.yaml included
([Landing](README.md#landing)); valgrind.yaml with run=full, since the slice adds what the leaf owns.

## What the plan leaves out

- The k = 0 limit of the linear leaf: a fixed k of 0 is refused in R; from a drawn or restored k the score's
  limit is -Inf for a leaf with positive weight and the draw has a limit only for a full-rank design; both
  paths give -Inf or NaN as main does, and non-finite-sweep-check stops such a fit.
- Exactness below about eps sqrt(Sum w |x|^2) / sigma for rank-deficient leaves: no measured route gives it;
  centering on one member might for exact ties (our own construction, a proof note owed).
- Exact draws for the band where the factor's answer degrades on a leaf whose rows do not span its
  coefficients (tied values, a duplicated column, fewer rows than coefficients), k / scale below about 1e-14.
  R's own QR errs as much on the same inputs. Such a fit stops:
  [S1b: the rounding check (engine tier, changes draws)](#s1b-the-rounding-check-engine-tier-changes-draws).
- Faster forms of the factor below the switch: cost there is immaterial to ordinary fits.
- The gp leaf's choleskyDecompose callers, and the gp k statistic as ||L^-1 f||^2.
- NEWS: none (linear and gp leaves are new in 1.0-0).

## Calls made in planning

Each with its alternative; D1 is the maintainer's and is not repeated here.

1. C1. The ridge rows go last under Householder (first loses accuracy: 1.1e-5 against 3.6e-15 at a one-row
   leaf at 1e-12). Alternative: first, as Givens takes them.
2. C2. The norm is guarded: the plain root where the sum of squares is a normal finite double, a scaled one
   otherwise, per the paper's page 508; bit for bit the plain value where the guard passes. Alternative: the
   plain root, finite and wrong from rho0 of about 1e-154 (4.5e-5 at 1e-160) and NaN by 1e-200.
3. C3. One predicate, rho0 infinite, for the score's and the draw's k = Inf limit; a NaN k propagates.
   Today the score maps a NaN k to 0 while the draw propagates it. Alternative: today's predicate on the ridge.
4. C4. Under (d) the zero-total-weight guard stays on today's path, and the factor path gets the same answer
   from its per-coordinate prior term. Alternative: one guard ahead of the switch for both paths.
5. C5. The factor is a free function beside the dense primitives, tested directly. Alternative: a private
   member reached through the test peer.
6. C6. Test references are closed forms and exact reductions, double-double only where it resolves the
   normal equations; not long double, which is double on arm64 macOS. Alternative: a double-double
   orthogonal factorization as the one general reference.
7. C7. No small-k arm in linear-exact.R: at k / scale near 1e-8 the exact posterior sits on the smallest
   trees and the arm would be a weak test (our arithmetic, not run). Alternative: add it with an R reference
   by qr() of the stacked system.
8. C8. Both switches (the gp one and the new one) are pinned twice: the predicate at the boundary and the
   leaf on each side bitwise against both paths with a non-vacuity check. Alternative: the predicate alone.
9. C9. z - e0 gets its own scratch vector. Alternative: keep the reuse with its comment.
10. C10. Two engine slices: S1 the switch (bitwise on ordinary scenarios), S2 copyfast (shifting).
    Alternative: one slice, which loses S1's bitwise proof that the switch touches only small-k leaves.
11. C11. Under (d) the crossproduct cache stays as it is. Alternative: none sensible; (d)'s point is today's
    path.
12. C12. The Householder scratch, (n_max + p)(p + 1) doubles per chain, is allocated on the first leaf below
    the switch, so ordinary fits pay no memory. Alternative: allocated at initialize (4.8 MB at 100,000 rows
    and p = 5 per chain, unused in ordinary fits), or chunked (S0: 256-row chunks as fast, accuracy below the
    band not measured).
13. C13. R's columns are copied into the row-major lower layout the existing back solve reads. Alternative:
    a stride argument on the solve.
14. C14. The first draft's constraint "no threshold on k or on a pivot" is withdrawn; no ruling states it,
    and it hid (d). Alternative: keep it as the plan's reading of "at every k".
15. C15. theta* = 25 eps / 1e-9 = 5.55e-6, from the measured 8.2 eps / theta bound with a threefold margin,
    holding today's error under about 3e-10 nats. Alternative: a rigorous bound from the Cholesky's backward
    error (Higham 2002, unread), carrying a factor near n eps, which would send large leaves of ordinary fits
    to the slower path.
16. C16. Below the switch, Householder with the gather order over Givens: better on many tied rows (2e-4
    against 4e-2 at 10,000 rows), and with the heaviest row first better at tiny first weights in the review's
    probe. Alternative: Givens, which needs no ordering for exact zeros. Step 6's row-order leaves decide: if
    the ordering fails them, Givens.
17. C17. copyfast is its own slice S2 under (d), void under the other routes. Alternative: inside S1.
18. C18 (S1b). The constant 256 eps, inside the measured window (66, 1660] eps for the decision's anchors.
    Alternative: 128 eps, the middle of the window for 0.1 sd against 1e-3, which stops 49 draws within
    0.01 sd against 96 and leaves none over 0.1 sd running either way.
19. C19 (S1b). Only the draw marks. Alternative: the score too, which would stop fits on proposals whose
    one-row leaves score exactly and are never drawn.
20. C20 (S1b). The ratio scaled per column by sqrt(M_jj). Alternative: by max_a sqrt(M_aa), which would
    mark a column of small scale beside a large one whose rows set it well.
21. C21 (S1b). Its own quantity name, "linear leaves". Alternative: "leaf values", whose message says the
    values are too large or not numbers, which these are not.
