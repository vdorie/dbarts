# Approximate draws: Polya-Gamma latents whose exact cost grows with their shape

Status: LANDED 2026-12-21: slices S1 (the certified density and one row's step), S2a (the marks), S2 (the
per-row rule in the sampler) and S3 (fractional weights and the setters) on main (dec-A561, dec-B993); S4, S5 and the
defaults study dropped 2026-12-30 (dec-B1146). Planned 2026-11-07
([approximate-draws: Polya-Gamma latents whose exact cost grows with their shape](../plans/approximate-draws.md#approximate-draws-polya-gamma-latents-whose-exact-cost-grows-with-their-shape)).
The proof and the S1 note beside it: [The accept-or-keep Polya-Gamma step: proof](approximate-draws-proof/README.md#the-accept-or-keep-polya-gamma-step-proof).
The unit draw the sums are made of has a proof of its own there: [The unit draw](approximate-draws-proof/README.md#the-unit-draw)
(dec-A665).

Removed 2026-12-30: the accept-or-keep step, with its proposal, the marks on the rows, `freshLatentsAfterChange` and
`$getLatentStepCounts()`. Rows of large totals take gamma latents instead, so no fit reached the step any more. What
is said of them below is a record.

The class: S1 neutral (no draw of any existing call moves); S2 shifting (seeded draws move where a row reaches the
mean draw, the rejection draw or the step); real shapes a new capability; the approximate settings posterior-changing where
a user selects them.

## The question

Each row of a logistic, binomial, logistic-hazard or negative binomial fit carries a Polya-Gamma precision
omega ~ PG(b, psi), redrawn every sweep. Today it is drawn exactly as the sum of b draws of PG(1, psi), so its cost
grows with the row's shape b (trials times weight, or count plus dispersion), and a real-valued b has no draw at
all. How is omega drawn at a cost that does not grow with b, exactly where that is possible, and approximately
only when a user asks?

## The exact route

At the start of each sweep, before the trees, a row takes an accept-or-keep step: it proposes omega' from q, a sum
of K + 1 gammas, and keeps omega' with probability min(1, r), r = f(omega') q(omega) / (f(omega) q(omega')),
otherwise keeps omega. f is PG(b, psi) and q the density of what the sampler actually draws: K gammas Ga(b, r_k)
at the target's first K rates, r_k = 2 pi^2 (k - 1/2)^2 + psi^2 / 2 formed as doubles (the first rounded down so
that r_1 < d_1), and one Ga(alpha, beta) matching the mean and variance of the remainder. The step leaves
PG(b, psi) invariant for every b > 0, psi and K >= 1, and rounding r_1 down makes it uniformly ergodic; the sweep
then leaves the joint posterior invariant. That is the proof's result ("The row kernel", "The sweep"); it is the
package's own construction, so it was proven by independent agents before the build.

K comes from a rule on D, the proposal's distance from f in closed form: the smallest K with b D(psi, K) below a
fixed tolerance (retired: [`ruleK`](../../src/bartcore/pgdensity.hpp)). The proposal is
retired: [`Proposal`](../../src/bartcore/pgdensity.hpp).

## The density, certified

The step needs log f and log q at two points each, and a decision taken on them must be the decision exact
arithmetic would take. Each density is evaluated as an enclosure: a midpoint and a radius, the true log density
within the radius, every rounding charged. One rule serves f and q at every shape and x > 0: the inverse Laplace
transform on the parabolic contour through the saddle point, by the trapezoid rule with an a priori bound (edge
lines on either side bound the discretization error; each dropped node's majorant and a monotone tail bound the
truncation). The node exponents are formed in a cancellation-free form relative to the saddle, and the lead term
x t_0 + log L(t_0) in double-double, so the radius stays near 1e-14 of the log density's scale at large shapes.

[`TargetDensity`](../../src/bartcore/pgdensity.hpp) is f, retired: [`GammaSumDensity`](../../src/bartcore/pgdensity.hpp)
is q (any sum of gammas); [`logDensity`](../../src/bartcore/pgdensity.hpp) evaluates either at a refinement level.
Double-double, with five functions whose relative errors are stated and tested against 200-digit references, is
[ddouble.hpp](../../src/bartcore/ddouble.hpp).

The certificate comes in three levels fixed in the code (retired: [`kLevelsF`](../../src/bartcore/pgdensity.hpp),
retired: [`kLevelsQ`](../../src/bartcore/pgdensity.hpp)): a cheap one (one edge line a side, at most 40 cells a line), a
middle one and the full default. Each is a complete bound; the step evaluates the cheap one and refines only when
the decision is not yet taken, and intersects the enclosures it has.

## The decision and close calls

The uniform is held as an interval of width 2^-53 from two 32-bit words of the chain's generator. The step accepts
when the enclosure of log r lies above the interval's upper end (or above 0), keeps when it lies below the lower
end, and otherwise refines. A decision taken is the one the exact uniform and exact r give. After the last level a
step still undecided is a close call: the row keeps its value, and the call is counted (S2 reports the count and
warns). The chance of a close call at a step is at most the floor, twice the enclosure's half-width (the four
densities' radii and the sum's rounding) plus the thresholds' slack and the uniform's grain
(retired: `stepFloor`); measured at the pins up to shape 1e6 it is at most 4.86e-12,
and over shapes and psi between the pins at most 9.48e-12, just below shape 1e5 at psi 0, where the older forms of
the density's nodes still serve; both are under the gate's 2.3e-11. retired: `stepRow` is the one-row step and
retired: `decideStep` its decision. Where the K rule finds no K up to 2^20, as at |psi|
1e6, the proposal takes retired: [`kCappedTerms`](../../src/bartcore/pgdensity.hpp), 1,024 terms; a row whose psi^2 / 2 is
not finite has no proposal, and its step is a close call.

## The per-row rule

Every row of a logistic, binomial, negative binomial or multinomial fit is
drawn by one rule ([`selectLatentDraw`](../../src/bartcore/pgdraw.hpp), kept per chain by
[`PolyaGammaRows`](../../src/bartcore/pgrows.hpp)). It reads the row's shape b, its psi and whether the row is
marked, never the row's omega, so each row keeps its conditional target. In order:

1. a psi or a b that is not finite gives NaN, as before;
2. where b |psi| is at least 2^222, omega is PG(b, psi)'s mean, b tanh(|psi| / 2) / (2 |psi|)
   ([`meanDraw`](../../src/bartcore/pgdraw.hpp));
3. at an unmarked row of shape 1,000 to 1e6, the accept-or-keep step from the row's value, where |psi| is below 2.25 or
   case 4 would take more than 400 + b / 20 pieces;
4. where |psi| is at least 2.25 and b over 1, a sum of exact rejection draws, one for each piece of the shape: as many
   pieces of p = max(1, floor(e^|psi| / 4)) as fit, and one of what is left, whole or not
   ([`drawPieces`](../../src/bartcore/pgdraw.hpp)); a b of 2^52 or more is first halved until it is below that, which is
   exact, and as many equal parts are drawn;
5. otherwise floor(b) PG(1, psi) units, as before, plus an exact rejection draw of the fraction where b is not whole
   ([`drawSplit`](../../src/bartcore/pgdraw.hpp)).

Cases 4 and 5 rest on one identity: independent PG(b1, psi) and PG(b2, psi) add up to PG(b1 + b2, psi). Windle, Polson and
Scott (2014) sum draws of smaller shape by it. The pieces, their size and the limit on their number are our own, and so is
the rejection draw each one takes ([`drawRejection`](../../src/bartcore/pgdraw.hpp)), from an inverse-Gaussian proposal; the
proof that the sum is the row's draw, a close call included, is bounds.tex's proposition on a sum of independent parts
([The proof](#the-proof)).

A rejection draw has no cap on its tries: each is accepted with probability (1 + e^-|psi|)^-b, at least 1/2 at a
fraction and e^(-1/4), 0.78, at a piece. A proposal that rounds to 0, which needs b below about 1e-160, is
taken as 2^-1074, the smallest double, without its test: where psi^2 2^-1075 is large the test at the raised value fails
at every try, and the draw would not end. The proof's algorithm section bounds what this changes by 2^-43.

Most tries need no enclosure. A test in plain doubles
([`decideQuickly`](../../src/bartcore/pgdraw.hpp)) compares the uniform with up to six terms of the left series, each
partial sum a bound on the acceptance probability, and settles a try that is further than 2^-30 from the sum. It settles
a try only as the enclosures would, so no draw, count of tries or close call depends on it; the rest go to the
enclosures.

A rejection draw can end in a close call too, as the step can: the row keeps its value, which is then not a fresh draw,
the call is counted, and the run warns. In a sum of pieces the first one ends the draw and keeps the whole row. A piece is
small enough that the left series settles nearly every try, and its chance of a close call is about 1.3e-14 at shapes up
to 1,000 and at most 5e-14 at any, from the widths of the last enclosures over 1,500 proposals a shape: measured means,
not a proven bound. So a row of m pieces has a chance of at most about 1.3e-14 m, 5e-12 at 400 pieces. At a shape of 1e6
a row that is not marked takes at most 50,000 pieces, past which it steps, of shape 20, whose chance is smaller: about
4e-10 for the row. A far larger error, in the units and the pieces alike, is that the uniform which picks a draw's root
lies on a grid of 2^-32; a row has at most about half as many pieces as units.

Cases 3 and 4 take a row where they cost less than the other draws open to it, to within round edges
(retired: `stepCostsLess`, [`rejectionCostsLess`](../../src/bartcore/pgdraw.hpp)), read off times
([kernels/pg_region - what each way to draw a row
costs](../../benchmarks/README.md#kernelspg_region---what-each-way-to-draw-a-row-costs)). A piece costs about one or two
units, so a row in pieces costs in proportion to b e^-|psi|, where the units cost in proportion to b at any psi. The step's
cost is about level in the shape up to 10,000 and grows from there, so the number of pieces it is worth grows with the
shape too. The edges were read off an AMD Ryzen 7 3700X and hold on an Apple M1 Max. An edge decides the time a row
takes and never its distribution: the units and the rejection draws are exact at every b and psi, and the step keeps
PG(b, psi). So a row may change draw as its psi crosses an edge from one sweep to the next: the choice reads b and psi,
both given when the latent is drawn.

A row is marked when anything outside its draw changes what omega is drawn from: its fit, offset, response, weight
or membership, the family's shape, the negative binomial r on a refresh whose draw moves it, and every row on the
sweeps the collapsed scale move takes. A marked row skips case 3 and is drawn fresh, and its draw clears the mark, so
the step only ever starts from a draw of the row's current conditional. A multinomial fit's rows are always drawn as
marked rows are, since the other categories' updates move each one's psi between its draws, and a close call there is
drawn again
([How omega is drawn](multinomial.md#how-omega-is-drawn)).

A sampler changed between sweeps draws every row fresh at every sweep from then on
(retired: [`SamplerOptions::freshLatentsAfterChange`](../../src/bartcore/sampler.hpp)). A state records that it was changed and,
where a row's shape can reach the step, which rows are marked, so a copy, a reload and a new sampler given the state go
on as the stored sampler does (retired: [`LatentHistory`](../../src/bartcore/combiner.hpp)). A state goes in as stored, its history
and marks with it: nothing checks that it was stored over the sampler's data, and a state from another sampler, which
`setState` takes, goes on from that sampler's latents.

Each chain counts its steps, its rows drawn in pieces, its fractions' rejection draws and its close calls
(retired: [`getLatentStepCounts`](../../R/dbarts.R)); a run with a close call warns once.

## What each slice builds

- S1: the certified densities, the proposal and the one-row step, unused by the sampler; their tests in
  tests/cpp (pins against reference tables generated in Arb, the double-double gate, the K table, the floor, the
  reach into both tails, the step's distribution); the timing harness, benchmarks/kernels/pg_step.cpp.
- S2: the per-row rule in the sampler for logistic, binomial and negative binomial rows, the marks a setter leaves,
  the counts and the close-call warning; its exact gates: the joint-distribution
  arms of benchmarks/R/geweke-mc.R, the single-tree posteriors of benchmarks/R/logistic-reference.R, the collapsed
  scale move's gate under the forced step and the simulation-based calibration arms of benchmarks/R/sbc.R.
- S3: real weights and shapes under the step, every setter taken at fractional shapes (dec-B607).
- Dropped (dec-B1146): the series with a moment-matched remainder as an approximate method, chosen by a tolerance.
- Dropped with it: the method by name at the doors users reach.

## The proof

The proof note, its scripts and the referee reports are in [The accept-or-keep Polya-Gamma step: proof](approximate-draws-proof/README.md#the-accept-or-keep-polya-gamma-step-proof):
the note gives the step's exactness, the density's a priori bound and its rounding in ball arithmetic. The S1 note
there, s1-evaluator.tex, states and proves what the engine's evaluator adds to the note's: binary64 ball rules,
the lean node form for f at large shapes and the second-order form for q, a smaller J_0 in the aggregated
majorant, the monotone tail's constants, log sinh past a double's range, the dyadic far tail for q, the edge lines'
distance cap and the uniform as an interval, with the cheaper certificate's settings.

Two more notes cover the stateless draws
([The density's bounds and the rejection draw](approximate-draws-proof/README.md#the-densitys-bounds-and-the-rejection-draw)):
bounds.tex proves the closed-form bounds and the left series, the decisions made through them, the mean draw, the
rejection draw and the sum of independent parts, in pieces or by the split; quick-test.tex proves that the test ahead of a try's enclosures changes no draw.

The enclosures assume that the platform's math library is accurate to two ulps, which
[test-math-library.R](../../inst/tinytest/test-math-library.R) checks on each platform. For sin and cos the assumption
stops at arguments of 2^16 ([`kTrigLimit`](../../src/bartcore/pgdensity.hpp)), past which the evaluator calls neither
and uses only that they lie in [-1, 1]: on x86 Windows their error grows with the argument.
