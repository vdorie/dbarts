# Referee: a Polya-Gamma draw as a sum of rejection draws

Verdict: holds with corrections. The code needs no change. The proposition does, and so do two documents plan.md does not name.

| claim | verdict | reason |
|---|---|---|
| 1. the sum is PG(b, psi), shapes exact | holds | Every partial remainder is a multiple of b's spacing and below b, so it is a double. The transforms multiply. 61,298 (b, psi) pairs through the loop, 0 mismatches against fmod |
| 2. the close-call kernel and its bound | holds after a change | The kernel's form and the plan's bound are right, but pi~ is stationary only at fixed (b, psi). The posterior is not exactly invariant for the whole chain, only within a bound |
| 3. redrawing gives pi~ | holds | Attempts are alike and independent. Redrawing only the undecided part gives pi~ too |
| 4. the rounding of the sum | holds after a change | bounds.tex says nothing of the split's sum. unit-draw.tex allows b 2^-53 for a sum of units, and m - 1 additions with m <= ceil(b/2) are inside it. Now stated, as (f) |
| 5. each part's own bounds | holds | b_i < 2^52 and fl(b_i abs psi) < 2^222 always; the last part of a sum of two or more is at least 2^-51, above the 1.1e-18 the y >= 9 step needs |

## Claim 2: the bound

M_i is a part's mean tries, at most e^(1/4) < 1.2841. c_i' is the chance that a try is undecided, c_i <= c_i' that it is undecided and U <= g.

- Distance of pi~ from PG(b, psi), in total variation: at most 1 - prod(1 - M_i c_i) <= sum M_i c_i. This is sharper than the plan's sum of
  2 M c / (1 - M c), which is also true, and needs a shorter proof.
- One update against an exact draw, from any old value: at most sum M_i c_i'. Over a run, add this over rows and sweeps.
- An unmarked row at its target moves by at most sum M_i c_i. A marked row that keeps a stale value moves by up to sum M_i c_i'; its mark stays and it is drawn
  at the next sweep, as now.

As a function of the number of pieces m, whatever the limit: at most 1.2841 m c'(p), p the piece. c' measured on the program's enclosures, as the count of
undecided cells of the 53-bit uniform, averaged over proposals (band-*.txt):

| piece p | 2 | 3 | 10 | 30 | 100 | 1,000 | 2,500 | 1e6 | 1e9 | 1e14 |
|---|---|---|---|---|---|---|---|---|---|---|
| c' | 2.5e-15 | 3.3e-15 | 5.0e-15 | 6.2e-15 | 8.4e-15 | 9.7e-15 | 1.2e-14 | 1.5e-14 | 2.1e-14 | 3.7e-14 |

A last part of shape below 2 has c' from 2.2e-16 to 2.5e-15.

| row | pieces | sum M c' |
|---|---|---|
| can step, limit 400, worst (b 1e6, p 2,500) | 400 | 6e-12 |
| can step, limit 400 + b/30, worst (b 1e6, p 30) | 34,000 | 2.7e-10 |
| cannot step, b 1e6, abs psi 2.25 | 5e5 | 1.6e-9 |
| cannot step, b 2e9, abs psi 2.25 | 1e9 | 3e-6 |
| the most the rule admits, b just under 2^52, abs psi 2.25 (b e^-abs psi 4.7e14) | 2^51 | 7, so no bound |

At a given b the worst abs psi is the edge, 2.25: about 1.6e-15 b. The bound passes 1 near m = 3e14, about a year of drawing for one row at 100 ns a piece.

For scale: the step's gate is 2.3e-11, which sums of up to about 2,800 pieces of size 30 stay under; 34,000 pieces do not. One rejection draw of shape 1e6 has up to
7e-9 today (approximate-draws.md). 1,000 rows of 34,000 pieces over 10,000 sweeps have a chance of about 0.3 percent of a warning; at 400 pieces, 0.006 percent.

The c' are measurements, not proven. The proven rounding (quick-test.tex) gives about 1.6e-11 for a try at b > 1 where its first term is at most 1, a thousand times larger.

## Checks run

- probe.cpp on the measured header: shapes; band; distribution (10 cells of 1 to 200 parts: mean, variance, three points of the transform and mean tries, all within 1.7
  standard errors); widen (provoked close calls: the rate is 1 - prod(1 - gamma_i) and the old value is kept).
- toy.py, exact rationals: 300 random sums, kernel, pi~, redraw and both bounds hold. 400 two-state Gibbs chains: the posterior is never exactly invariant and never moves by more
  than sum M c'.
- exact.py, 40 digits: the mass of q g is (1 + e^-abs psi)^-b at 7 shapes, 0.01 to 25; f_2 convolved with f_1.3 and f_0.2 is f_3.3 and f_2.2.

## What else changes

In bounds.tex (apply.py makes these and split.tex's change; bounds-new.tex builds with no warning, 16 pages):

1. "What is proven", last item: whole shape or fraction becomes a sum of parts.
2. What is the project's own: the size of the parts, e^abs psi / 4, and the close-call bound. Summing smaller shapes is published (Windle, Polson and Scott, section 4.3 and
   section 6, parts of shape 1 to 4), and is already cited.
3. prop:igreject: the last sentence, on fl(b log1p(e^-abs psi)), and the end of its proof go; the rule no longer reads it.
4. "Close calls": the call ends the row's draw, not one try's.
5. prop:igdraw: "the row's draw is the exact draw rounded" becomes "a draw".

Beyond it, not in plan.md:

6. texparts/p1.tex, "The algorithm": Fresh(b, psi) is "one rejection draw of the whole shape ... (region (I))", and Algorithm 1 names region (I).
7. The comment of `drawPieces` gives "a piece being whole" as the reason the shapes are exact; it also needs b < 2^53.

quick-test.tex and unit-draw.tex need nothing.

## Not checked

- c' is a mean over 1,500 proposals a cell (120 from p = 1e4 to 1e13, 4 past it, 600 at 30 and 2,500), so a rare wide enclosure could be missed. The widest seen at any proposal is 3.8e-14.
- The evaluator's error past shape 1e6 rests on its own bound, as today. The quick test and evaluator proofs were taken as they stand.
- unit-draw.tex's figures (10 2^-32 a unit, 1e-14 for the normal) are quoted from it, not derived again.

## Calls

- Total variation is sup |P(A) - Q(A)|, as in p1.tex; the present prop:split uses the integral, twice that.
- An option, not needed for correctness: where a row redraws, redraw only the undecided part. Same distribution, and it saves the other parts.
