# Rows of large totals: latents whose cost does not grow with the counts

Status: BUILT 2026-12-30 (dec-B592, dec-B1128, dec-B1139, dec-B1146); lands as one with its gates
([large-totals.md](../plans/large-totals.md)).

## In plain words

A logistic, binomial, negative binomial or multinomial fit gives each row a latent variable at every sweep. Given the
latents the data look normal, and trees can be drawn. The usual latent is Polya-Gamma. Two things go wrong with it as
the counts of a row grow. It takes a time in proportion to the row's *total*: the trials, or for a negative binomial
the count plus the shape. And it holds the fit in place far more tightly than the data do, wherever successes are rare or a
count is far above the shape, so that the chain hardly moves however long it runs.

Rows of a total of 100 or more take other latents here. Their cost is the same at any total, and they hold a row about as
loosely as its data do. They have one weakness: given them the data are only nearly normal. So a sweep over a
forest's trees is a proposal, which is kept or undone by one ratio over those rows. With that step the
draws are from the exact posterior, whatever the normals are. The normals are close, so few sweeps are undone.

With negative binomial counts of shape 5 on 200 rows, the 95 percent intervals of a default fit held the true mean in
94, 33 and 4 percent of rows by the Polya-Gamma latent, at means of 10,000, 100,000 and 10 million. By these they held
it in 99 percent at 10,000 and at 10 million ([What was measured](#what-was-measured)).

Every statement that the exactness needs is proved below, and marked **published**, with the page that was read, or
**ours**. [Published and ours](#published-and-ours) lists the sources.

## The likelihood

Rows i = 1..n have a linear predictor eta_i = o_i + f(x_i), o_i known and f a sum of trees. S is the state: the trees and their leaf
values, of one forest or several. With a total N > 0, successes 0 <= y <= N and odds u = exp(eta - t), a row has the
likelihood

    L(eta) = u^y / (1 + u)^N .                                                                              (1)

- Binomial: N trials, t = 0. A weight that counts copies of the row multiplies y and N.
- Negative binomial, mean exp(eta) and shape r: N = y + r, t = log r. A weight multiplies both.
- Multinomial counts y_1..y_K of sum N: given the other categories' predictors, category k has (1) with y = y_k and
  t = log sum_{l != k} exp(eta_l).

Neither y nor N need be whole. The shape and the other categories' predictors are held while the trees of one forest
are drawn. psi = eta - t is the log-odds.

Given a Polya-Gamma latent omega ~ PG(N, psi) the row is normal in eta with precision omega (Polson, Scott and Windle
2013, Theorem 1). omega is near N tanh(|psi| / 2) / (2 |psi|), while the row itself says only N u / (1 + u)^2 about eta.
The ratio of the two is 2.15 at odds of 10 or 1/10, and 72 at odds of 1,000 or 1/1,000. A chain's steps shrink with its square root.

## The latents of a row

[`GammaRows::draw`](../../src/bartcore/gammarows.hpp) draws them, given eta, in the order of this section.

**1. A gamma variable.** Let s = 1 and l = y ("up"), or s = -1 and l = -(N - y) ("down"). Draw x as a gamma variable of
shape N and rate 1 + u going up, 1 + 1/u going down. Then the joint density of the data and x is, as a function of eta,

    exp( l eta - x e^(-s t) exp(s eta) )                                                                    (2)

and integrating x out gives back (1). *Proof.* (1 + u)^-N = int x^(N-1) exp(-x (1 + u)) dx / Gamma(N). The integrand
times u^y is exp(y log u - x u) in eta. For down write (1) as u^-(N - y) / (1 + 1/u)^N and apply the same to 1/u. []

From here on e^(-s t) is part of x, so that the kernel is exp(l eta - x exp(s eta)).

**2. A Poisson number.** To put normals in the place of this kernel one must know about how large Lambda = x exp(s eta)
is, and that may not be read off the current fit ([Two rules on what a choice may read](#two-rules-on-what-a-choice-may-read)). x alone does not
say: at a small rate it is near N whatever the rate is. So draw m ~ Poisson(c Lambda), c = 1/2. Given x and m the kernel is
the same, with l' = l + s m for l and x' = (1 + c) x for x. *Proof.* The Poisson probability is, in eta,
exp(-c x e^(s eta) + s m eta). Multiply and collect. []

m is conditioned on, so anything may be a function of it. It tells Lambda to a relative error of 1 / sqrt(c Lambda), and
costs a precision larger by 1 + c.

**3. A normal.** Let f_a(e) = exp(a e - exp(e)) / Gamma(a), the density of the log of a Gamma(a, 1) variable. For every a > 0,
with e = log x' + s eta,

    exp( l' eta - x' exp(s eta) ) = C exp( (l' - s a) eta ) f_a(e),   C free of eta.                        (3)

*Proof.* a e = a log x' + a s eta and exp(e) = x' exp(s eta). [] So a may be any function of what is
conditioned on. The one used is a = 3 max(m, 1/2) ([`centralShape`](../../src/bartcore/gammarows.hpp)), which is (1 + c)
Lambda as m tells it.

Let g_a = sum_k p_k N(m_k, s_k^2) be a mixture of normals close to f_a. Draw a label b with probability p_k N(e; m_k, s_k^2) /
g_a(e), and put the normal of part b in the place of f_a in (3). With the exponential in (3) that is a normal in eta: a response
and a weight, which the trees take as they take any row's.

**4. A hold.** Where a row lies far below its count, the exponential in (3) would send it past where g_a is any good. A
normal v ~ N(eta, 1 / kappa) is drawn there too, and its density multiplies the kernel; integrating v out gives
back what was there. With T = s l' - a and h the longest move,

    kappa = max(0, T / log(1 + h / sqrt(a) + h^2 / (3 a)) - a)                                              (4)

([`heldPrecision`](../../src/bartcore/gammarows.hpp)), which lets the row rise by about h of its own standard deviations
in a sweep. h is 3 or 1, one for all rows, by a fair coin at each sweep. With 3 alone, a leaf that holds one row far below
its count and others near theirs can have every sweep undone; with 1 alone all is slower. This is the one part that rests on
trials and not on an argument for its size. Its exactness is as the rest's.

## Two rules on what a choice may read

**Which rows.** A row takes these latents if N >= 100 and no forest weighs any row by anything but 1
([Several forests, and weights](#several-forests-and-weights)). It takes a Polya-Gamma latent otherwise.

**Up or down.** The precision a row is held with grows with its expected number of successes going up, of failures
going down. The rarer is the better guide, by two guesses at the odds: those of the row's own data, and those of the data
as a whole, for a count at the row's offset and for trials whatever the offsets. The row goes up if their product is at
most 1 ([`RowTotals::goesUp`](../../src/bartcore/gammarows.hpp)).

**Claim.** Which rows, up or down, a and kappa may be any functions of the data, N, r, the offsets, m, and coins thrown apart from
the state. They may not depend on the current fit, nor on the direction of
the sweep ([The block: a sweep, kept or undone](#the-block-a-sweep-kept-or-undone)), nor on whether a sweep was undone.

*Proof.* Let q be the choices for all rows. For a fixed q, drawing the latents from p_q(A | S) and then moving S by a kernel that
leaves p_q(S | A) invariant leaves the posterior invariant. So does a mixture over q whose weights are free of S. If q
follows S, the move aims at p_{q(S)}(. | A) while the joint density where it arrives, S', is that of q(S'), another model:
invariance fails in general. The direction is independent of S, but it moves with the step. Latents chosen by it would
tell of it, and given them it would no longer be independent of S. Whether a sweep was undone is a function of the
path. []

The accept step does not repair a breach of these rules. r may be read though it is drawn, since it is drawn before
the latents and with none of them in its conditional, so that it is then held as y is.

No choice reads the history: a run that is continued, saved and restored, or whose data changed between sweeps needs
nothing carried over.

## The block: a sweep, kept or undone

Hold all latents A and labels b. Let gamma(S) be the prior times every row's normal kernel, the Polya-Gamma rows' among
them, and

    W(S) = the product over the rows of large totals of f_a(e_i(S)) / g_a(e_i(S)) .

**Claim.** Given (A, b), S has a density proportional to gamma(S) W(S). *Proof.* The joint is pi(S) p(A | S) prod P(b_i | e_i).
The first two factors are the prior times the kernels (3), and the label's probability is p_b N(e; m_b, s_b^2) / g_a(e). Regroup. []

A step that proposes S' by a kernel Q *reversible* for gamma, and keeps it with probability min(1, W(S') / W(S)), leaves
that density invariant, since gamma(dS) Q(S, dS') min(W(S), W(S')) is symmetric.

The draw of one tree is reversible: its structure moves by a kernel reversible for its marginal under gamma, and its leaf
values are then drawn from their conditional. A sweep over the trees in one order, F = P_1 P_2 ... P_T, is not. Its
reverse is the sweep back, B = P_T ... P_1:

    gamma(dS) F(S, dS') = gamma(dS') B(S', dS) .                                                            (5)

**The step.** A forest has a direction d, forward or back, thrown once by a fair coin
([`SweepDirection`](../../src/bartcore/combiner.hpp)). Propose S' by the sweep in direction d. With probability min(1,
W(S') / W(S)) go there and *keep* d. Otherwise stay at S and *turn* d round.

A block that begins with every leaf value of its forest at 0, as a fit starts, is kept whatever its ratio. That set has probability 0, so no
claim here changes; with k held at Inf, where every chain stays in it, the sweep proposes the fit it has and the ratio
is 1. A linear leaf's values are its coefficients. "Begins" is as the sweep finds the leaves, before the shift of
level.

**Claim.** The step leaves (S given (A, b)) x (d a fair coin) invariant. *Proof.* Write p for gamma W, normalized, and
alpha(S, S') for the probability. What arrives at (S', F) is what an accepted sweep forward brings, and what stood at (S', B) and
was refused:

    int p(dS) F(S, dS') alpha(S, S') / 2 + p(dS') [1 - int B(S', dS) alpha(S', S)] / 2 .

By (5) and W(S) alpha(S, S') = W(S') alpha(S', S) the first integral is p(dS') int B(S', dS) alpha(S', S) / 2, and the two add up to
p(dS') / 2. The same for (S', B). []

d is then independent of S, so everything else that leaves the posterior invariant and does not read d leaves the joint as it is. That
binds the code around the sampler too, and no accessor hands d out. d is saved with the state. A fair coin at every
sweep in the place of d is exact as well, but a sweep back after a sweep forward draws the last trees again at once, and
mixing suffers.

**It cannot be skipped.** With the accept step and one fixed order the results are wrong, and can be further off than with
no accept step at all.

*A monotone tree* moves by a birth or a death, and then all its leaves are drawn one after another, each given the rest: R
= P G_1 ... G_h. Its reverse is G_h ... G_1 P. In a sweep back such a tree therefore draws its leaves first, in the reverse
order, and then makes its move.

## What an undone sweep puts back

[`TreeBlock`](../../src/bartcore/chain.hpp) puts back all that the sweep over the trees wrote: trees, leaf values, fits and
running sums. A sweep that is stopped, or runs out of memory, inside a block is put back too, its direction as it was, since
the trees drawn so far are part of a proposal not yet judged. The random number generator is not put back.

Everything else that a sweep does stands outside the blocks, in this order: the
rescaling of leaves against k ([collapsed-scale-move.md](collapsed-scale-move.md)) and the shape r, both of which read (1) and no latent; the latents; the
shift of level between a forest's trees ([level-fiber.md](level-fiber.md)); the blocks; the leaf prior's k; the split weights of `dart()`. Each is
a kernel that leaves the distribution of S given what it holds invariant, and none reads d.

- An undone sweep does not undo the shift that came before it. Undone with the trees, it would be part of the proposal,
  which would then not be reversible.
- k is drawn after the block is decided, from the number and squares of the leaves that stand. The sums are *taken
  again* over those leaves: their last values will not do, since the rescaling and the shift have moved the leaves. Whether
  k's prior is chi or half-t changes nothing here: both draws read the current k and those two sums alone.
- Saved trees and the fits at test rows are written after the decision.

## Several forests, and weights

Where eta is a sum of forests' fits, each times a multiplier, the trees of one forest are one block, with a ratio and a direction
of their own, the other forests held. The multipliers of one forest, drawn at once given the latents, are one reversible update,
so a block with a ratio and no direction, and no rule for a start at 0, as the prior of their size stays proper there; two
forests' multipliers under one ratio would be a fixed order again. The labels serve all blocks in turn, since each step leaves the
same distribution invariant, and W(S) is then taken at the fit that the last block left. In a multinomial fit the latents of a
category are drawn just before its trees, and its block is decided before the next category begins.

`$setForestWeights()` multiplies a row's precision in the trees of one forest and nowhere else. Unless every such weight
is 1 the forests are drawn from conditionals of different joint distributions. There is then no posterior to be exact for,
and what the chain settles at may depend on the latents. So while any is not 1 every row of the fit takes a
Polya-Gamma latent, and the fit is what it was before these latents.

Rows out of the likelihood (weight 0, no trials, or switched off) have no latent and no factor in W.

## The left tail

Far to the left f_a falls like exp(a e), and every normal falls faster, so with normals alone f_a / g_a grows without
bound there. A row is there only if m = 0: it is all successes or all failures, or nearly, and its fit has run off. The ratio
would refuse every step back. So at the least center, a = 1.5, and at no other, the mixture has one part more
([`LeftTail`](../../src/bartcore/gammarows.hpp)).

With R = sqrt(a) and x = R (e - log a), f_a is f(x) = exp(a + R x - a exp(x / R)) up to a constant. Let t(x) be the sum of the
normals on that scale, D = 2 a standard deviation, E = -28.3 an edge, and

    h(x) = exp(a + R x) Phi((E - x) / D),   g(x) = t(x) + h(x),   U = E + D^2 R .

**Claim.** h is a mixture of normals of one standard deviation: h(x) = int_{-inf}^{U} V(mu) N(x; mu, D^2) dmu, with V(mu) = exp(a - a D^2 / 2
+ R mu). Given x and that the row falls to h, its mean is mu = x + D^2 R + D Z, Z a standard normal given Z <= (E - x) / D. *Proof.*
R mu - (x - mu)^2 / (2 D^2) = R x + R^2 D^2 / 2 - (mu - x - D^2 R)^2 / (2 D^2). Integrate over mu <= U. []

**Claim.** With the label k of a normal or (h, mu), drawn given x by its share of g(x), and f / g with this g in W, all of the
above stands. *Proof.* The label has a density, by counting on the normals and by length on mu, which is positive and adds up to 1.
For (h, mu) the row's factor in the joint density is exp((l' - s a) eta) f(x) V(mu) N(x; mu, D^2) / g(x), and V(mu) is free of S: a normal
kernel times f / g, as for any label. Nothing uses the mass of h. []

On the left f / g <= f / h <= 1 / Phi((E - x) / D), at most 2 for x <= E, and it tends to 1.

The engine takes g to be t for x > E + 8.5 D. That is right because h is there under the rounding of t, not because the draw and
the ratio agree on it: a row that fell to h keeps its label while its fit moves, and a cut where h still counts would have to
refuse a block that carries such a row across. A cut nearer than about 8 D would need that.

## The chain reaches the posterior

**Claim.** Let k be held at a finite value or have any proper prior, and suppose that the sampler whose latents are all Polya-Gamma converges to
the posterior from every state. Then so does this one.

*Proof.* (i) The posterior, with a fair coin for each direction, is invariant by the claims above.

(ii) *From almost every state.* Which structures a tree can pass to depends on that tree alone. A proposal that the Polya-Gamma latents can lead
to be taken, or declined, so can these, since m and omega have no upper bound and x can put the normals' centers
anywhere. Leaves, multipliers, r and k are drawn from densities. W is positive and finite, so every block can be kept. Hence what that
sampler reaches from S in some number of sweeps, this one reaches from (S, d) with d as it was. A direction can also turn, from every state, if
its block has a row of a large total whose multiplier in that forest is not 0: add a number to all leaf values of one tree, and as it grows
one way some row's f_a / g_a falls like exp(-exp(e)) while the others' rise at most like exp(const e^2). (A block that can
never hold such a row never turns, and its d is no part of the state.) So the chain is irreducible and has no period, and
Proposition 2 of Roberts and Rosenthal (2006, page 3) gives convergence from almost every state.

(iii) *From every state.* A sampler that moves in parts, each of which may be refused, can satisfy (ii) and still fail from some states
(same paper, Example 9, page 8). It does not if every part moves at some time with probability one (Theorem 12, page 10, for
single coordinates; for blocks we argue the same way, by induction on their number). Suppose the blocks of a set A, and only they, are
never kept. Let H be the chain that leaves those blocks out, built from the same random numbers, the proposals and coins of A
having numbers of their own. A refused block leaves nothing behind but its turned d, so until a block of A is kept
the two agree in all of S. H converges to the posterior given what it cannot move: the structures of A's trees, and their leaf
values up to scale and shift. It can reach all of that by the first sentence of (ii). Those leaf values are not all 0, or the block would
have been kept. So that distribution is proper under any proper prior on k: with the leaves at r u, u fixed, their scale and the leaves that
move integrate to a constant over k's powers, and the prior of k is left. Let eps(S) be the least chance, over the
directions, that a sweep from S keeps a block of A. It is positive everywhere, so above some eps on a set C of
positive probability, and H enters C for ever with probability one. At each entry the true chain keeps a block of A with chance eps at least,
whatever its past. So one is kept at some time, by the conditional Borel-Cantelli lemma. From when every block has been kept S has a
density with respect to the posterior, and by Theorem 6 there (page 4) convergence from every state follows. []

Two cases stand outside. A chi prior of infinite scale has no proper posterior. And with the level shift on and k drawn, this
does not cover a start whose trees are constants, not all 0, that add up to 0.

No rate is shown, and none should be read in: W has no upper bound where m >= 1.

## Reading the latents

`$getLatents()` returns a Polya-Gamma precision a row. A row of a large total has none, and its label and normal are not
something a caller may condition on as if they were the likelihood: that would leave out W. So a read draws one: omega ~ PG(N, psi) at
the fit that stands, the r that the sweep used, by a generator of its own
([`PolyaGammaResponse`](../../src/bartcore/model.hpp)). It costs what that draw costs, a time that grows with N.

**Claim.** A caller who updates its unknowns phi between sweeps by a kernel that leaves p(phi | S, omega, r) invariant leaves the joint posterior
invariant. *Proof.* After the sweep (S, r, phi) has the posterior, and omega drawn from its conditional given them makes the joint that of the
augmented model, in which the caller's step is a Gibbs step. The next sweep draws r, and then all latents given (S, phi). []

The read's generator is seeded by a hash of the chain generator's state, so a run goes on as if nothing had been read, and
two reads with no sweep between are equal. The two streams are independent as those of two seeds are taken to be.

## The table of mixtures

[log_gamma_mixture.hpp](../../src/bartcore/log_gamma_mixture.hpp) holds them, written by
[log-gamma-mixture.R](../../benchmarks/R/log-gamma-mixture.R). For exactness it needs only positive shares, finite means, positive
standard deviations, and the same numbers in the labels as in W. Its quality decides how often a sweep is undone and how
tightly rows are held.

On the scale x = sqrt(a) (e - log a) every parameter is a cubic in 1 / sqrt(a), over a >= 12 (ten normals) and 1.5 to
12 (sixteen), so that there is no largest a. The fit is by least squares on log f - log g over the
quantiles of f at normal scores of -7.5 to 6.5, tails included, since a sweep is undone by how much log(f / g) varies over the
places that rows visit. Its standard deviation under f is at most 3.0e-4 a row, at a = 1.5, and under 1e-6 from a = 250 up. No finite
mixture is exact, since f_a's right tail falls like exp(-exp(e)): an accept step, or an error, there must be.

## What holds it

At the shipped table a refusal is rare, and a fault in what it does would hide. `dbarts:::setGammaRowTestSettings()` makes the
table worse, which leaves the posterior what it was, until 4 to 9 blocks in 10 are undone, and gives every row these latents
whatever its total. The gates are the `large` arms of the exact-posterior scripts ([benchmarks/README.md](../../benchmarks/README.md)), each against a quadrature or an
enumeration that shares no code with the sampler: every kind of move, linear and monotone leaves, k under both priors, r drawn and held, offsets,
masks, weights, several forests and their multipliers, categories, and a larger sampler on the latents. Two statistical ones run at totals up to a
million, `geweke-mc.R` and `sbc.R`. The component tests hold a row alone (`gammarows`) and what a refusal puts back
(`gammablock`). [mutation-battery.R](../../benchmarks/R/mutation-battery.R) names, for each way found of getting this wrong, the gate that fails.

## What was measured

On one core of a server, 75 trees, 4 chains of 500 + 500 sweeps, over 23 or 24 kinds of
counts, each beside a Gaussian fit of the same surface with matching noise:

| rows | seconds a default fit, middle (least to most) | Gaussian | effective draws, middle kind | Gaussian |
|---|---|---|---|---|
| 1,000 | 2.4 (1.9 to 7.1) | .7 | 20 | 43 |
| 10,000 | 23 (18 to 63) | 5 | 9 | 13 |

- **Time against the total.** 4,000 sweeps of 200 trees on 1,000 rows take 4 s at any number of trials. With Polya-Gamma latents they took 20 s
  at 100 trials and a rate near 1/2, 3.6 minutes at 1,000, and 40 minutes to 2 hours at 100,000.
- **Coverage.** Intervals of 95 percent held the truth in 97.8 percent of rows at 200 rows, the Gaussian fits' in 98.3; 97.9 and 98.1 at
  1,000. At 10,000 rows 94.8 and 91.9, from one data set a kind. There 1,000 sweeps are few for either.
- **Very rare events on few rows.** With 200 rows of a million trials at a rate of one in a million, the error of the log-odds was .83
  against .48 for the Gaussian fit. The prior is centered at a rate of 1/2, and the trees do not come that far in 1,000 sweeps. With the overall
  log-odds given as an offset it was .24.

## What else was tried

- *An accept step for each tree.* Exact in any order for trees that are not monotone, but it needs the ratio over all
  rows at every tree. It moved no better and did not free a stuck chain.
- *An accept step for each row, on its latents.* The error is not in how the latents are drawn but in f_a not being g_a, so the trees'
  target stays as it was.
- *A finer mixture and no step.* Not exact, and the error adds up over rows, so at some number of rows it would show.
- *The count itself as the center a.* Good where every count is near its mean; elsewhere rows sit in the tails of f_a.
- *A center held from the burn-in.* A sampler run by other code has no burn-in.
- *A share of sweeps with Polya-Gamma latents*, to free stuck chains: such a sweep costs what these latents are there to save.

## Published and ours

Published, with the pages read:

- The Polya-Gamma latent: Polson, Scott and Windle (2013), Theorem 1, page 7 of the preprint.
- The gamma variable going up: Murray (2021; arXiv 1701.01503), equation (8), page 10 of the preprint, and pages 11 and 12. Going down it is the gamma of
  the mixture-of-Poissons form of a negative binomial, which is textbook.
- Mixtures of normals for the log of a gamma variable, with the count as the center, and a table of them: Fruehwirth-Schnatter, Fruehwirth, Held
  and Rue (2009), sections 2.1 and 2.3 of the manuscript of 29 May 2007.
- An altered model's update as the proposal of an accept step: the surrogate transition method, as Fox, Cui and
  Neumayer (2020, arXiv 2009.08782), pages 5, 13 and 14, describe it; Duan, Johndrow and Dunson (2018), pages 3 to 6; and with f / g and held labels,
  Gardini, Greco and Trivisano (2025, arXiv 2502.04938), page 12.
- A direction kept until a refusal: Andrieu and Livingstone (2019, arXiv 1906.06197), section 3.3, page 12, equations (8) to (10).
- The density h: the exponentially modified normal, turned round; for instance Plancade, Rozenholc and Lund (2012, arXiv 1112.4180), equation (3), page 5.
- Convergence: Roberts and Rosenthal (2006), as cited above.

Ours: taking whichever of up and down serves a row; the Poisson number m; a center other than the count, the rest carried by the
exponential in (3); the hold (4) and its coin; a sweep over trees as the one proposal, with the direction kept; the continuous
part of the mixture; the table and how it is fitted; and the steps of the convergence proof for blocks. Independent referees
checked the claims and proofs before the engine was written; a later one checked the proof of convergence and asked for the rule
on leaf values at 0. The left tail came after the first, and was checked by numbers in the engine's review.
