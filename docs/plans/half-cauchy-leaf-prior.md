# half-cauchy-leaf-prior: half-Cauchy and half-t priors on how much the trees vary

Status: LANDED 2026-12-30 (dec-B1143), pull request 264: 3212854f7 to 7c7246f37.

agent: one opus implementer; a blind critique before; one opus reviewer who runs the mutants.
rng: NEUTRAL, bit for bit, for every call that could be written before; the new priors are new posteriors.
window: 1.0-0.
budget: about 470 lines and 5.5 agent-hours.

## Goal

`halfcauchy(scale)` on a leaf prior's `k` or `sd` and `halft(df, scale)` on its `sd` work wherever `chi()` and
`invchi()` do, exact gates cover them, and no other fit's draws move.

    bart(x, y, k = halfcauchy())                               # scale 2 if left out
    bart(x, y, leaf.prior = normal(sd = halfcauchy(1.5)))      # scale required
    bart(x, y, leaf.prior = normal(sd = halft(3, 1.5)))        # both required

`halft(1, s)` is the same prior as `halfcauchy(s)`. `k = halft(3, 2)` is an error that points to `sd`. The scale and
the degrees of freedom are any positive finite numbers. The maintainer's condition was that the build be
straightforward: no second mechanism, no new state, no change to the shipped header's fields.

## The model

With c = `k.scale` and m trees, the forest's sd is s = c / k and a leaf's is s / sqrt(m). For s half-t of nu degrees
of freedom and scale A, put q = c / A. Then (k / q)^2 = (A / s)^2 is F(nu, 1), whatever m is. At nu = 1 that is k
half-Cauchy of scale q; at another nu it is no half-t, hence `sd` only. q = c / A is `invchi`'s mapping too, so a named
sd is restated as it is there.

## The draw

One step for every nu. With M leaves counted and R = (sum of squared leaves) / (2 leaf.scale^2), a sweep does

    G ~ Gamma((nu + 1) / 2, 1);   S = sqrt(k^2 + q^2 / nu) / sqrt(2 G);
    k^2 ~ Gamma((M + nu) / 2, rate = R + 1 / (2 S^2)).

The last is the chi prior's draw at nu degrees of freedom and scale S.

Derivation. s^2 | a ~ inverse gamma(nu / 2, nu a) with a ~ Gamma(1 / 2, rate 1 / A^2) gives s half-t(nu, A). So
a | s ~ Gamma((nu + 1) / 2, rate = nu / s^2 + 1 / A^2). With s = c / k that rate is (nu k^2 + q^2) / c^2, so
a = c^2 G / (nu k^2 + q^2). Given a, k^2 = c^2 / s^2 has a Gamma(nu / 2, rate nu a / c^2) prior, and
nu a / c^2 = G / (k^2 + q^2 / nu) = 1 / (2 S^2). a depends on k alone, so it is drawn afresh each sweep and nothing
joins the state.

The representation is published: Huang and Wand (2013), equation 1, for any nu; Makalic and Schmidt (2016), equation 7,
for nu = 1. The change of variable from s to k is ours.

- At k = Inf, S takes its value at k = 0, so a chain left there by an improper prior comes off when it is given one of
  these.
- The rescaling moves (probit, logistic) read the prior along k e^-v, which is
  -nu v - (nu + 1) log hypot(1, sqrt(nu) k e^-v / q). It replaces the chi prior's -(k e^-v / s)^2 / 2, and the probit
  step's test for an improper conditional does not apply, since this one is always proper.
- A draw from the prior is the chi draw with no leaves at scale q / (sqrt(nu) |N(0, 1)|). The prior's median k is
  q / t_{.75, nu}, which sizes a forest that takes its size from this prior.
- A large nu ties a to k, so k moves less in a sweep. In a simulation of the step alone with 100 leaves, 20,000 draws
  were worth about 1,800 at nu = 1, 1,900 at 30 and 500 at 300. There is no cap; the help says it.

## Where

Wherever `chi()` is taken, by the same code: every family but multinomial, linear leaves, forests sharing a total, a
mean forest beside a variance forest, hurdle's two parts, `xbart`. Refused where `chi()` is: multinomial, a monotone
constraint, `forest(sd = )`.

- Engine: [`KHyperprior`](../../src/bartcore/model.hpp) holds the degrees of freedom, the scale and which of the two
  families it is, and is copied whole.
- C interface: `kIsDrawn` of 2 in [dbarts.h](../../inst/include/dbarts/dbarts.h) names a half-t prior; no field is new.
- R: [`halfcauchy`](../../R/model.R) and [`halft`](../../R/model.R); every prior under which k is drawn is a
  [`dbartsDrawnHyperprior`](../../R/A_class.R).

## Gates

- [k-draw-exact.R](../../benchmarks/R/k-draw-exact.R): k after one sweep against its distribution given the k before
  and the leaves the sweep drew, at nu = 1 and 3 from an ordinary k, and from k = Inf on one forest and on two sharing
  k. From a huge finite k, q is lost beside it and a draw that forgets q passes.
- [probit-k-scale-exact.R](../../benchmarks/R/probit-k-scale-exact.R): the posterior of k and the leaves of a frozen
  tree against quadrature, under both links, at nu = 1 and 3.
- [test-leaf-prior-half-t.R](../../inst/tinytest/test-leaf-prior-half-t.R): one prior in each spelling draws the same;
  a prior written into a live sampler is the one it runs; the prior itself; what names it.
- The equivalence harnesses, bit for bit, and the four snapshot files.
