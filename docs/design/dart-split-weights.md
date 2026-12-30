# The split weights of dart(): what the prior is, and how they are drawn

Status: BUILT 2026-12-29 (dec-B1126, dec-B1127): the step below is [`DartPrior::update`](../../src/bartcore/model.hpp)
on what [`DartSplits::tally`](../../src/bartcore/model.hpp) counts in the trees.

## The prior in plain words

BART grows a tree from its root. A node splits with a chance that falls with its depth, on a column drawn evenly from
those that can still split there. `dart()` keeps all of that and learns how likely each column is. Each of the
forest's q columns has a weight, the weights s_1, ..., s_q sum to 1, and a node takes its column from those that can
still split there, with chances in proportion to their weights. With equal weights it is `bart()` without `dart()`.

A column can still split at a node if some cut of it is left after the splits above the node, and the user's
`interactions()` and `blocks()` allow it. A yes/no column is used up by one split on it, for the nodes below. A column
that sends every row the same way, called constant here, can split nowhere. It is still one of the q.

The weights have a prior with one number, alpha, which says how even they are: small, and a few columns hold most of
the weight. Written out,

    lambda = alpha / (alpha + rho) ~ Beta(a, b)                              a = 0.5, b = 1, rho = q unless given
    s ~ Dirichlet(alpha / q, ..., alpha / q)
    a node at depth d with some column that can split does so with chance base / (1 + d)^power,
      on column v with chance s_v / (the sum of s over the columns that can split there), at a cut drawn as in bart()

A forest is thrown away, alpha and s with it, where any leaf of any tree holds no row, and drawn again. So the prior
of alpha and s that a fit runs under is the one above times the chance, given s, that no leaf is left empty. Where no
cut can leave a leaf empty it is the one above as it stands.

Two things follow.

- The weights of the constant columns enter no split. At the default rho the trees do not notice whether those
  columns are counted in q. With rho or alpha given they do: the prior is then the stated one on all q weights, and the
  columns that vary share what the constant ones leave.
- Given alpha and s the trees are independent in the prior. It is still not right to hold alpha and s and draw again
  only the trees that failed: that is another prior.

## Why the counts alone are not enough

Were every column usable at every node, s given the trees would be Dirichlet(alpha/q + m_1, ..., alpha/q + m_q), m_j
the splits on column j. Under this rule each split on v also brings 1 / s(A), s(A) being the sum of the weights of the
set A of columns that could split there. A column that was not to be had at a node did not lose there, and the counts
alone treat it as if it had.

With three yes/no columns, one tree in 8 cells and alpha held at 3, benchmarks/R/fresh-latents-exact.R works the
posterior mean of the weights out as .454, .313 and .233. The step that counts alone gives .36, .33 and .31.

## The step

Notation. M is the set of the q columns and kappa = alpha/q. A(b) is the set of columns that can still split at an
internal node b, and s(C) the sum of s over a set C. A node with one column in A(b) had no choice to make and is left
out. Over the other nodes, m_j is the number split on column j.

Sort M into classes: U_0, the columns that can never split, and U_1, U_2, ..., such that each A(b) lies within one of
them. With `blocks()` these are its sets, less U_0; otherwise there is one, M less U_0. Class g has u_g columns. A
node is *short* if its A(b) is not all of its class, and N_g is the number of nodes of class g that are not short.
Alpha is drawn on a grid even in log alpha, with p(alpha) proportional to lambda^a (1 - lambda)^b. In this order:

    (1) G_g ~ Gamma(u_g kappa + N_g, 1)                                        for each class g >= 1
    (2) l_b = E_b s(U_g) / (G_g s(A(b))),   E_b ~ Exponential(1)               for each short node b, g its class
    (3) R_j = 1 + the sum of l_b over the short nodes b with j in A(b)         1 for j in U_0
    (4) alpha on the grid, with probability proportional to
          p(alpha) x prod_(g >= 1) Gamma(u_g kappa) / Gamma(u_g kappa + N_g)
                   x prod_j Gamma(kappa + m_j) / Gamma(kappa) x R_j^(-kappa)
    (5) h_j ~ Gamma(kappa + m_j, 1) / R_j  with that alpha,   t_j = h_j / (the sum of h over j's class)
    (6) alpha on the grid once more, with probability proportional to
          p(alpha) x prod_(g >= 1) Gamma(u_g kappa) / Gamma(kappa)^(u_g) x prod_(j in U_g) t_j^kappa
    (7) with this last alpha:  H_g ~ Gamma(u_g kappa, 1) for every g, 0 included, and for j in U_0
          h_j ~ Gamma(kappa, 1), t_j as in (5)
    (8) s_j = t_j H_g / (the sum of the H's),  j in U_g

Where no node is short, (1) to (5) draw alpha and the t_j exactly from their distribution given the trees. With alpha
held, (4) and (6) are left out.

**The order matters.** Nothing that reads s may come between (4) and (5). (7) must follow (6): the classes' shares and
the constant columns' weights drawn at the alpha of (4), and kept, give a wrong answer. The trees read the t_j alone,
so an error there shows only in a read of such a weight together with alpha. That is why dart-exact.R reads the mean of
lambda s_j^2 for a constant column and of lambda times the square of a block's share. The mean of lambda s_j would not
do: given alpha the mean of such an s_j is 1/q, whatever alpha is.

## Why it is right

*One class, no constant column.* Given the trees, alpha and s have density proportional to

    p(alpha) Gamma(alpha) / Gamma(kappa)^q x prod_j s_j^(kappa + m_j - 1) / prod over short b of s(A(b)).

Put g_j = G s_j. Take for (alpha, g, l) the density

    p(alpha) Gamma(alpha) / Gamma(alpha + N) x prod_j g_j^(kappa + m_j - 1) exp(-g_j R_j) / Gamma(kappa),

N being the nodes that are not short. The exponent is G plus the sum of l_b G s(A(b)). Integrating each l_b out gives
1 / (G s(A(b))), and then G out gives Gamma(alpha + N), which cancels: the density above is left. Under the joint one,
(1) and (2) draw G and l given alpha and s; (4) draws alpha given l with g integrated out; (5) draws g given both. So
the step draws l given (alpha, s), then (alpha, s) given l, which is a Gibbs sampler of two blocks.

*Classes.* Given alpha, a Dirichlet splits into the classes' shares, Dirichlet(u_0 kappa, u_1 kappa, ...), and the
weights within each class over their sum, Dirichlet(kappa, ..., kappa), all independent. Each s_v / s(A(b)) is a
t_v / t(A(b)) within one class. So the trees read neither the shares nor the weights within U_0, which can be
integrated out through (1) to (6) and drawn from their prior, at the last alpha, in (7). (6) is alpha given the t_j of
the classes that can split.

*The sweep.* The step reads the trees, alpha and s, and no leaf value or latent. It keeps their distribution given all
the rest. So it may stand anywhere in the sweep, if each other step also keeps the distribution of what it changes given
the rest, and if what a step integrates out is drawn exactly, given the rest, before anything reads it. A step that may
keep an old value, as the logistic latents' may, meets the first of these.

*The tree moves need no change.* The chance s_v / s(A) of a birth's column stands in the prior and in the proposal, and
cancels. A change of a rule brings the ratio of the factors at the nodes below it.

## The arithmetic

The weights can pass below the least double, so they are kept as logs. A log Gamma(k, 1) draw is the log of a
Gamma(k + 1, 1) draw plus log(U) / k. A column is drawn by its log weight less the largest among the columns that can
split there. The sum in R_j is the total over the short nodes less the nodes where j cannot split, unless these make
more than half of it: there the difference would lose digits, and the sum is made over the nodes where j can split.
s(A(b)) is formed the same way. A chain's state and a stored sampler hold the logs, as `dart.log.weights`.

The grid of alpha has 1,000 points even in log alpha, from where the Beta prior has 1e-8 of its mass below to where it
has 1e-8 above, or less of it: the ends are where a simple bound on the density leaves 1e-8. A grid even in lambda
misses the prior's lower tail, where the posterior is when few columns matter. alpha / q stays between 1e-300, under
which the log of a gamma draw can overflow, and 1e24, over which the weights differ by less than their draws round. The
first cuts the prior short only for a below about 0.01, the second only for b below about 0.1.

## What is published, and what is ours

Published:

- The rule. BART's prior chooses the column "uniformly from the available predictors" (Chipman, George and McCulloch
  1998; "the uniform prior on available variables" in their paper of 2010). With learned weights it is Assumption 1 of
  Linero (2018): "draw a new predictor according to s and try again". One thing differs. There a column can split at a
  node by the values its rows hold; here by the rules above the node, and a cut that leaves a side without a row is
  refused.
- The Dirichlet prior on s and the Beta prior on alpha / (alpha + rho): Linero (2018). The a = 0.5, b = 1 and rho = q
  of the paper's examples are the defaults here.
- That the counts alone do not serve this rule, and a step that does, with alpha held: Linero (2018), supplement S.2,
  Algorithm 1. It draws, for each node, the tries that failed. Where the columns left hold little weight they are very
  many.
- One exponential draw a choice in place of those tries, for choices among a subset with gamma weights: Caron and
  Doucet (2012), section 4. Their section 5.1 redraws the total and calls that useless where only the normalized
  weights matter. Here (1) is part of the step.

bartz, a public Python program, has drawn columns by this rule by default since July 2026 (dec-B1126).

Ours, with no published source we know of:

- the classes, so that blocks and constant columns do not slow the step;
- N_g in (1) and (4), so that a node with nothing used up needs no exponential;
- leaving out the nodes with one column to choose from;
- drawing alpha within the step, with g integrated out, and a second time in (6);
- the grid's points and ends;
- the argument that the whole sweep stays right.

The design's author derived these. Two independent referees, neither of whom saw the other's report, worked through
the step for one class, alpha's draw and the argument for the sweep, and proved them. The second found that nodes
with one column can be left out. The first proved the classes and found the order of (6) to (8), which the author
derived again.

## The check before 1.0-0

`dart()` was compared with the BART package's sparse prior and with `bart()` alone, 75 trees and four chains each, on
32 real data sets and seven published simulated problems (dec-B1129). It looked for harm, and cannot say which rule is
better, since the packages differ in much else.

- On the real sets `dart()`'s error was 0.6 percent lower than the BART package's for numeric outcomes (1.5 lower to
  0.3 higher) and 4 percent lower for yes/no outcomes (7.8 to 0.1 lower). Most of the second goes once dbarts fills
  gaps, or fixes k at 2, as the BART package does.
- On the simulated problems it did better than the BART package on four, no differently on two, and 1 percent worse
  where all 100 columns matter. On a problem with 58 real columns its 95 percent intervals held the truth for 91
  percent of new rows, the BART package's for 92.
- In runs 16 times as long on Friedman's problem with ten columns, its coverage rose from 97.6 to 98.6 percent, and
  the BART package's did not clearly change. The rule is not the cause: in one small sampler with either rule, on 100
  data sets, coverage rose by 0.45 points under this rule and 0.56 under the BART package's.
- Data of yes/no columns alone, where the rules differ most, were hardly in it. In a trial of that sampler, 20 data
  sets of each kind, this rule had 12 and 20 percent less error where some columns do not matter, and 5 percent more
  where all do.

The rule stays (dec-B1142).

## The checks

- [`benchmarks/R/dart-exact.R`](../../benchmarks/R/dart-exact.R) lists every tree on designs small enough and holds the
  sampler to the exact posterior: one tree and two, constant columns with rho given, `interactions()` with a maximum
  order of 2 and of 1, two blocks, and the prior draw. Its answer uses none of the step above.
- [`benchmarks/R/fresh-latents-exact.R`](../../benchmarks/R/fresh-latents-exact.R) does so for one logistic tree with
  alpha held, once with every latent drawn afresh and once with latents that may be kept.
- [`testColumnWeightsDistribution`](../../tests/cpp/test_grow.cpp) holds a grown tree's first split to its exact
  distribution under unequal weights, at the root and where a column is used up.

The first two fail on the counts alone, which was the step before this one.

## Decided against

The BART package draws the column from all q and refuses a split whose column has no cut left. That has no setting here
(dec-B1127). With equal weights it is not BART's prior, and each refused split tilts the weights away from the prior
that was stated.

## References

- Caron, F. and Doucet, A. (2012). Efficient Bayesian inference for generalized Bradley-Terry models. Journal of
  Computational and Graphical Statistics. Read as arXiv:1011.1761.
- Chipman, H. A., George, E. I. and McCulloch, R. E. (1998). Bayesian CART model search. Journal of the American
  Statistical Association 93, 935-948.
- Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART: Bayesian additive regression trees. Annals of
  Applied Statistics 4, 266-298.
- Linero, A. R. (2018). Bayesian regression trees for high-dimensional prediction and variable selection. Journal of
  the American Statistical Association 113, 626-636, and its supplement.
