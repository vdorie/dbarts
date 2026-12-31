# Approximate draws: Polya-Gamma latents whose exact cost grows with their shape

Status: LANDED 2026-12-21 (S1 to S3, dec-A561, dec-B993); the accept-or-keep step and its certified density REMOVED
2026-12-30 (dec-B1139); S4, S5 and the study of which draw should be the default DROPPED the same day (dec-B1146). Planned 2026-11-07
([approximate-draws: Polya-Gamma latents whose exact cost grows with their shape](../plans/approximate-draws.md#approximate-draws-polya-gamma-latents-whose-exact-cost-grows-with-their-shape)).

## The question

Each row of a logistic, binomial, logistic-hazard, negative binomial or multinomial fit whose total is under 100
carries a Polya-Gamma precision omega ~ PG(b, psi), redrawn every sweep, b the trials times the weight, or the count
plus the dispersion. So does every row of a fit that weighs a forest by anything but 1, and a row of a large total
when its latent is asked for. How is omega drawn exactly at any real b, and at what cost? Rows of a total of 100 or more
take another latent, whose cost does not grow ([large-totals.md](large-totals.md)).

## The per-row rule

Every Polya-Gamma row is drawn by one rule ([`selectLatentDraw`](../../src/bartcore/pgdraw.hpp), kept per chain by
[`PolyaGammaRows`](../../src/bartcore/pgrows.hpp)). It reads the row's shape b and its psi and never the row's omega,
so each draw is a fresh one. In order:

1. a psi or a b that is not finite gives NaN;
2. where b |psi| is at least 2^222, omega is PG(b, psi)'s mean, b tanh(|psi| / 2) / (2 |psi|)
   ([`meanDraw`](../../src/bartcore/pgdraw.hpp));
3. where |psi| is at least 2.25 and b over 1, a sum of exact rejection draws, one for each piece of the shape: as many
   pieces of p = max(1, floor(e^|psi| / 4)) as fit, and one of what is left, whole or not
   ([`drawPieces`](../../src/bartcore/pgdraw.hpp)); a b of 2^52 or more is first halved until it is below that, which is
   exact, and as many equal parts are drawn;
4. otherwise floor(b) PG(1, psi) units plus an exact rejection draw of the fraction where b is not whole
   ([`drawSplit`](../../src/bartcore/pgdraw.hpp)).

Cases 3 and 4 rest on one identity: independent PG(b1, psi) and PG(b2, psi) add up to PG(b1 + b2, psi). Windle, Polson and
Scott (2014) sum draws of smaller shape by it. The pieces and their size are our own, and so is
the rejection draw each one takes ([`drawRejection`](../../src/bartcore/pgdraw.hpp)), from an inverse-Gaussian proposal; the
proof that the sum is the row's draw, a close call included, is bounds.tex's proposition on a sum of independent parts
([The proof](#the-proof)).

A piece costs about one or two units, so a row in pieces costs in proportion to b e^-|psi|, where the units cost in
proportion to b at any psi. The edge, |psi| 2.25, was read off times
([kernels/pg_region - what each way to draw a row
costs](../../benchmarks/README.md#kernelspg_region---what-each-way-to-draw-a-row-costs)) on an AMD Ryzen 7 3700X and
holds on an Apple M1 Max. It decides the time a row takes and never its distribution, so a row may change draw as its psi
crosses it from one sweep to the next.

A rejection draw has no cap on its tries: each is accepted with probability (1 + e^-|psi|)^-b, at least 1/2 at a
fraction and e^(-1/4), 0.78, at a piece. A proposal that rounds to 0, which needs b below about 1e-160, is
taken as 2^-1074, the smallest double, without its test: where psi^2 2^-1075 is large the test at the raised value fails
at every try, and the draw would not end. The proof's algorithm section bounds what this changes by 2^-43.

Most tries need no enclosure. A test in plain doubles
([`decideQuickly`](../../src/bartcore/pgdraw.hpp)) compares the uniform with up to six terms of the left series, each
partial sum a bound on the acceptance probability, and settles a try that is further than 2^-30 from the sum. It settles
a try only as the enclosures would, so no draw, count of tries or close call depends on it; the rest go to the
enclosures.

A try whose uniform falls inside the last enclosure is undecided, a close call: the row's whole draw is thrown away and
made again, the call is counted, and the run warns.

## How exact it is

A redrawn row is PG(b, psi) given that every try was decided, so its distribution is within the chance of a close call,
in total variation, of PG(b, psi). By quadrature of the program's own enclosures over the proposal that chance is at most
5.6e-14 for a piece of any shape the rule makes and 1.9e-14 for a fraction, and at most 2.1e-15 b for a row of shape b
in pieces: under 1e-12 at any total below 100, and 2e-9 at a million, which only a fit with a forest weight or a read
of the latents draws so. With the certified density these were as large: 1e-14 to 4e-14 a piece, 4e-10 at a million.

A far larger error, in the units and the pieces alike, is that the uniform which picks a draw's root lies on a grid of
2^-32; a row has at most about half as many pieces as units.

## What was removed

A row of shape 1,000 to 1e6 used to take an accept-or-keep step: a proposal from a sum of gammas, taken or not by the
ratio of two certified densities. It cost about the same at any of those shapes, but the trees then moved as slowly as
Polya-Gamma latents let them, which at large counts is hardly at all. It also held only from a draw of the row's current
conditional, so every row that anything had touched was marked and drawn fresh. Rows of large totals now take
the other latent, and with it went the step, its proposal, the marks, `freshLatentsAfterChange` and
`$getLatentStepCounts()`. The certified density had one use left, the last resort of a rejection draw's test, where it
turned a chance of a close call that is already under 1e-13 into a smaller one; it went too. The proofs of both are kept
([The accept-or-keep Polya-Gamma step: proof](approximate-draws-proof/README.md#the-accept-or-keep-polya-gamma-step-proof)),
and the plan says what each slice built.

An approximate draw by choice (S4, S5) was dropped before it was built (dec-B1146): with the time of large totals gone
there was little left for it to save.

## The proof

`unit-draw.tex` proves the draw of a unit ([The unit draw](approximate-draws-proof/README.md#the-unit-draw)). Two more notes
cover the rejection draw
([The density's bounds and the rejection draw](approximate-draws-proof/README.md#the-densitys-bounds-and-the-rejection-draw)):
bounds.tex proves the closed-form bounds and the left series, the decisions made through them, the mean draw, the
rejection draw and the sum of independent parts, in pieces or by the split; quick-test.tex proves that the test ahead of a try's enclosures changes no draw.

The enclosures assume that the platform's log, log1p and exp are accurate to two ulps, which
[test-math-library.R](../../inst/tinytest/test-math-library.R) checks on each platform.
