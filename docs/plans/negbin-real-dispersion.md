# negbin-real-dispersion: an estimated negative binomial size that is any positive number

Status: LANDED on dbarts main, 2026-12-26 (pull request 205, d02204aed to 521335d0c), ruled by the maintainer (dec-B1068); the calls are in dec-A712, and the code's refusal wording replaces the one quoted in S1.6. Written against main c4aa6214f and revised the same
day by its blind critique ([The critique](#the-critique)). Board 44.5, item 326895196.

agent: opus for S1 and its review with mutants; sonnet for S2 and its review; opus for S3 (gate scripts, records).
rng: POSTERIOR-CHANGING for negative binomial fits with an estimated size: the prior's support and the draw both
change. Fits with a held whole size, and every other family, are neutral.
window: before 1.0-0, and before the default-prior study (board 45) and the k step (board 45.1).
budget: about 900 changed lines (engine 180, R and messages 60, tests/cpp 300, tinytest 80, benchmark scripts 200,
help, NEWS and design notes 100). 13 agent hours, against the board's 12. Compute: under 1 hour on one core, beside
the usual suites.

## Goal

A negative binomial fit estimates its size r on every positive number, so data with r below 1 are fit as they are and
not at r = 1. A user may also hold r at any positive number. The sampler stays exact.

## Context

**What decides the item: there is no gap in the latent draw.** Main draws PG(b, psi) exactly at every real b > 0,
below 1 too, since pull request 110 (the per-row rule, [`PolyaGammaRows`](../../src/bartcore/pgrows.hpp), the draws, [`selectLatentDraw`](../../src/bartcore/pgdraw.hpp),
the proof, [The accept-or-keep Polya-Gamma step: proof](../design/approximate-draws-proof/README.md#the-accept-or-keep-polya-gamma-step-proof)). The whole part of b is a sum of PG(1, psi) units and the
fraction is an exact rejection draw. [negative-binomial.md](../design/negative-binomial.md) sections 2B and 7 still
say no exact draw exists; S3 corrects them.

Checked by a run (private build of main, arm64 laptop under load): 48 cells of b from .1 to 1000.5 and psi 0, 2, 5
have means within 1.9 standard errors and variance ratios .98 to 1.02. Microseconds a row, fresh draw:

| b | psi 0 | psi 2 | psi 5 |
|---|---|---|---|
| .1 | .26 | .23 | .23 |
| .5 | .49 | .26 | .23 |
| 1 | .06 | .06 | .05 |
| 2.5 | .55 | .35 | .24 |
| 10 / 10.5 | .45 / .92 | .56 / .80 | .42 / .35 |
| 100 / 100.5 | 4.2 / 4.7 | 5.4 / 5.6 | 1.7 / 1.7 |
| 1000 / 1000.5 | 42 / 43 | 53 / 54 | 40 / 40 |

A fraction adds .2 to .5 microseconds a row (.8 at worst). A row whose b is unchanged since its last draw may use the
accept-or-keep step instead, at about 50 microseconds for any b from 1,000 to 10,000 ([benchmarks/README.md](../../benchmarks/README.md),
pg_region; not rerun here).

**The model** (dec-B170). y_i ~ NB(size r, mean mu_i), log mu_i = eta_i = f(x_i) + c + o_i, psi_i = eta_i - log r,
omega_i ~ PG(w_i (y_i + r), psi_i).

**The step today** ([`NBResponse::refreshLatents`](../../src/bartcore/model.hpp), [`NBShapePrior`](../../src/bartcore/model.hpp)).
Before the trees, each sweep: (1) r is drawn given f and y, omega summed out, on {1, 2, 3, 4, 5, 6, 8, 10, 12, 15,
20, 30, 50} with prior weights r exp(-.1 r); (2) omega is drawn given (r, f, y), every row fresh if r moved
(`markEveryRow`); (3) the working response is rebuilt. The trees follow given (omega, r).

**The invariance, which does not depend on the grid.** Target pi(r, omega, f | y), proportional to
p(f) p(r) prod_i NB(y_i | r, exp(eta_i))^{w_i} PG(omega_i | w_i(y_i + r), psi_i). Let K(r -> r' | f) be any kernel that leaves
p(r | f, y) invariant. Steps (1) and (2) send (r, omega, f) to (r', omega', f) with omega' drawn fresh, so

    integral p(r | f, y) p(omega | r, f, y) K(r -> r' | f) p(omega' | r', f, y) d(r, omega)
      = p(r' | f, y) p(omega' | r', f, y).

The trees' step leaves p(f | omega', r', y) invariant. So the sweep keeps pi. Three conditions: K never reads
omega; every row's omega is drawn fresh and exactly after r moves (the accept-or-keep step is not valid then, since
it is invariant for the old r); nothing that conditions on omega runs between (1) and (2). Main meets the first and
third. It meets the second but for close calls: a fresh draw that rounding cannot settle keeps the row's old omega
(retired: [`PolyaGammaRows::settle`](../../src/bartcore/pgrows.hpp)), which was drawn at the old r. The chance is under 1e-13 a draw at small
shapes and near 1e-8 at a shape of 1e6. S1 draws such a row again, as the multinomial does (`drawFresh`).

**Nothing here is our own construction**, so no dec-B591 proof is owed. Drawing r with omega summed out and then
omega at once is partially collapsed Gibbs (van Dyk and Park 2008; Murray 2017, supplement, does the same for his
count model). The slice step is Neal 2003 (stepping out, his Figure 3; shrinkage, Figure 5). The exact fraction
draw was proven and landed with approximate-draws.

**How peers do it** (each read in the installed source, or in the paper):

| Package | Names it | Default prior on the size | How drawn |
|---|---|---|---|
| rstanarm 2.32.2 `stan_glm.nb` | reciprocal_dispersion (the size) | exponential(1) | NUTS |
| brms 2.23.0 `negbinomial` | shape (the size) | inv_gamma(.4, .3) | NUTS |
| MASS 7.3.66 `glm.nb` | theta (the size) | none: maximum likelihood | Newton |
| mgcv 1.9.4 `nb` | theta (the size) | none: ML or REML | outer iteration |
| bartisan 0.1.0 (BART, [CRAN](https://cran.r-project.org/web/packages/bartisan/index.html) 2026-10-28) | theta (the size) | gamma(.01, .01) | slice on log theta, width 1, one update a sweep |
| Murray 2017, log-linear BART | kappa (the size) | beta-prime(5, 3) in his application | random walk on log kappa, tuned to .23 acceptance |

All parameterize by the size, none restricts it to whole numbers, and the one BART package on CRAN with this family
uses the step proposed here. `nbinom(shape = )` stays (dec-B189).

**What the floor at 1 costs now.** Simulated smooth log means, 5 columns, mean count about 5, 75 trees,
trial build, today's grid against the slice:

| Truth | n | RMSE of the log mean, grid | slice | 95% cover, grid | slice |
|---|---|---|---|---|---|
| r = .1 | 300 (40 data sets) | 3.18 | .46 | .66 | .98 |
| r = .3 | 300 (40) | .86 | .34 | .93 | .99 |
| r = 1 | 300 (40) | .24 | .24 | .99 | .99 |
| r = 3 | 300 (40) | .20 | .20 | .99 | .99 |
| r = 10 | 300 (40) | .16 | .16 | .99 | .99 |
| r = .3 | 2,000 (1) | .69 | .20 | .85 | .99 |

(cover is averaged over new rows; the slice at n 300 under exponential(.1), the last row under gamma(2, .1).) At n 300 the interval
for r covered the truth in 88 to 98 percent of the 40 sets, and never on the grid below 1. Five of the default-prior study's twelve real data
sets have r below 1 ([nbinom-default-study.md](nbinom-default-study.md)).

## Decision

1. **The grid goes; r is any positive number, estimated or held.** Ruled by the maintainer (dec-B1068).
2. **REPLACED by brms's inverse gamma(.4, .3), cut at a million (dec-B1087, 2026-12-27;
   [2C: the prior](../design/negative-binomial.md#2c-the-prior)).** As built here:
   **the stand-in prior until the study: exponential with rate .1**, over gamma(2, rate .2). The coordinator's call,
   since the default-prior study rules before any release.
   Neither is claimed as the best default; dec-B559 asks a study for that. Both are as near to the grid's prior as a smooth
   one comes, and exponential(.1) does better on small data with small sizes. The spread beside r is 1 / sqrt(r), the
   relative spread of the counts beyond Poisson, since the variance is mu + mu^2 / r:

   | prior | r: 5, 50, 95 percent points | spread: 5, 50, 95 | P(r < 1) |
   |---|---|---|---|
   | the grid | 2, 8, 30 | .18, .35, .71 | 0 |
   | exponential(.1) | .5, 6.9, 30 | .18, .38, 1.40 | .095 |
   | gamma(2, .2) | 1.8, 8.4, 24 | .21, .35, .75 | .018 |
   | exponential(1), rstanarm's | .05, .7, 3 | .58, 1.20, 4.42 | .63 |
   | beta-prime(5, 3), Murray's | .5, 1.7, 6.8 | .38, .76, 1.39 | .23 |

   100 fresh data sets of 50 rows a truth, the same sets and seeds under each prior, 1,000 draws. Log score of new
   counts less that of gamma(2, .2), paired; higher is better:

   | truth | .1 | .3 | .6 | 1 | 3 | 10 | Poisson |
   |---|---|---|---|---|---|---|---|
   | exponential(.1) | +.013 | +.006 | +.013 | +.012 | -.002 | .000 | +.004 |
   | its standard error | .005 | .003 | .003 | .002 | .001 | .001 | .001 |
   | the grid | -.291 | -.135 | -.013 | +.004 | -.001 | -.001 | +.001 |
   | exponential(1) | +.013 | +.012 | +.021 | +.024 | -.003 | -.041 | -.066 |
   | beta-prime(5, 3) | -.012 | +.005 | +.017 | +.023 | +.001 | -.017 | -.020 |

   How often the 95 percent interval for r holds the truth:

   | truth | .1 | .3 | .6 | 1 | 3 | 10 |
   |---|---|---|---|---|---|---|
   | exponential(.1) | .93 | .93 | .88 | .81 | .86 | 1.00 |
   | gamma(2, .2) | .87 | .86 | .80 | .68 | .81 | 1.00 |
   | exponential(1) | .94 | .95 | .92 | .97 | 1.00 | .00 |
   | beta-prime(5, 3) | .66 | .80 | .87 | .91 | .99 | .99 |

   At 300 rows exponential(.1), gamma(2, .2) and exponential(1) are within .001 of each other up to a truth of 3. At 150
   rows the critique has the two candidates within .004. What would change the call: the study.

The order of work is not a question: this comes first ([How it meets boards 45 and 45.1](#how-it-meets-boards-45-and-451)).

Settled here, with the alternative each was chosen over:

3. **The step: one slice update a sweep of x = log r, width 1, stepping out at most 20 times, shrinkage.** Metropolis
   on log r needs a scale: the posterior sd of log r ran from .05 (n 2,000) to .7 (n 50), so it would have to adapt. The
   slice at width 1 took 4.8 to 6.0 evaluations a sweep over n 50, 200, 2,000 and r .2, 1, 5, 50; lag-1
   autocorrelation stayed under .06 with the mean held; moments matched quadrature. A width of .25 cost up to 12
   evaluations, 2 up to 7. A finer real grid would reuse today's code but keeps two ends and a rounding. A conjugate draw
   (Zhou and Carin's table counts) needs the logit form dec-B170 left. Stepping out without limit, as first built, let
   one draw from a poor start put r at 1e-300, where the fits' running total keeps no digit
   (negative-binomial.md, [2A: how r moves](../design/negative-binomial.md#2a-how-r-moves)).
4. **The density evaluated**, up to a constant, with A the rows of mask 1 and weight above 0:

        log h(x) = log p(r) + x + sum_c n_c [lgamma(c + r) - lgamma(r)] - Y x
                   - sum_{i in A} w_i (y_i + r) log(1 + exp(eta_i - x)),   r = exp(x).

   The `+ x` is the Jacobian. Y is the weighted total, sum_{i in A} w_i y_i. n_c is the weight of the rows in A whose
   count is c, over the distinct positive counts, built when the response, mask or weights change. One evaluation costs (distinct counts + 1)
   lgamma and one product a row; exp(eta_i) is taken once a sweep. The grid took no lgamma a sweep and 13 products a row.
5. **The ends.** As r goes to 0 the likelihood falls as r to the number of positive rows, and is flat when every
   count is 0; as r grows it flattens at the Poisson. The prior is proper, so the posterior is at both. No bound on r is
   needed. The prior's tail is also the cost control, as a row costs about .05 microseconds a unit of r. Under brms's
   prior, whose 99 percent point is near 40,000, fits at n 50 cost the same as others at truths .1 and .3 and 25
   times as much at truth 1 (r reached 1e8); at truth 3 the 60 fits had not ended when the run's 15 minutes ran out. The
   99 percent point is 33 under gamma(2, .2) and 46 under exponential(.1).
6. **r is stepped on every sweep, whatever the counts.** So every row is drawn fresh on every sweep, and the
   accept-or-keep step, about 50 microseconds at any b from 1,000 to 10,000, is no longer used where r is estimated. A fit then takes 3 to 6 times
   as long, measured, at mean counts near 10,000 ([Constraints](#constraints)). Stepping r on one sweep in m
   is as exact and was in the first draft. It is dropped: it saves nothing where rows are redrawn after a change
   between samples, it can hold up warmup, and no gate has counts large enough to test it. No release had this
   family, so nobody loses speed they had.
7. **The start stays 8**, near the prior's median. A moment estimate was not tried.

## Constraints

- Time, ms a sweep, grid then slice under exponential(.1), one core, 5 columns:

  | rows | mean count | r | trees | grid | slice | ratio |
  |---|---|---|---|---|---|---|
  | 50 | 5 | 1 | 75 | .057 | .071 | 1.2 |
  | 200 | 5 | 2 | 75 | .147 | .211 | 1.4 |
  | 1,000 | 5 | .5 | 75 | .60 | .88 | 1.5 |
  | 1,000 | 5 | 3 | 75 | .64 | 1.03 | 1.6 |
  | 1,000 | 5 | 3 | 200 | .96 | 1.35 | 1.4 |
  | 1,000 | 3 | Poisson | 75 | 2.7 | 3.1 | 1.2 |
  | 10,000 | 5 | 3 | 75 | 5.9 | 9.8 | 1.6 |
  | 1,000 | 1,000 | 3 | 75 | 29 | 41 | 1.4 |
  | 200 | 10,000 | 3 | 75 | 15 | 45 | 2.9 |
  | 100 | 100,000 | 3 | 75 | 98 | 109 | 1.1 |
  | 1,000, flat mean | 10,000 | 3 | 75 | 70 | 262 | 3.7 |
  | 1,000, flat mean | 10,000 | 20 | 75 | 56 | 344 | 6.1 |
  | 300, flat mean | 100,000 | 20 | 75 | 302 | 944 | 3.1 |

  At ordinary counts most of the rise is the fraction draw, one a row. The worst cases have mean counts near 10,000 and an
  r that the grid never moves: the grid then takes the accept-or-keep step at every row, and the slice draws the units. The
  builder reports a profile, and trades no exactness for it.
- At n = 50 with truth .1 or .3, chains started at .2, 8 and 50 can still disagree after 2,500 sweeps (R-hat of log r over 1.05): in 2 and 7 of 20 data
  sets under exponential(.1), 5 and 10 under gamma(2, .2), 0 and 4 under exponential(1), 7 and 13 on the grid. Few rows
  allow two accounts, a rough forest or a small size. It is the model's and the prior's, not the step's; it goes to
  the study, and the mixing gate stays off that cell.
- No change of the state's format or of the shipped C header's signatures: the size is a double throughout.
- 0.9-34 has no negative binomial family (run: `bart2(family = "nbinom")` stops with "unknown arguments: 'family'"),
  so no saved fit or call is owed compatibility.
- Out of scope: an argument for the size's prior (until the study names one); a 1/r spelling; residual df's
  grid (`student`), which is another item's; large-count approximations (board 68 to 70); real weights on counts.

## Steps

S1, S2 and S3 are one branch and merge into main together, so help never says "whole" while the code takes .5.

**S1. The engine: step, prior and real sizes everywhere. Tier: changes draws. 6 hours, review included.**
Files: src/bartcore/model.hpp, pgrows.hpp, chain.hpp, sampler.hpp, facade.hpp; src/bridge_core.cpp,
src/R_interface_bartcore.cpp, src/sampler_build.cpp; R/family.R, R/data.R, R/augmentation.R; inst/include/dbarts/dbarts.h
(comments); tests/cpp; the tinytests named in step 7; benchmarks/R/negbin-exact.R, frequency-exact.R; docs/design/feature-matrix.md.

1. `NBShapePrior`: the grid, its weights and `drawIndex` go; in come the prior's density, a draw from it
   (used by `drawScalarHyperparametersFromPrior`) and the slice step of calls 3 and 4. The prior is a gamma(a, b) with a and
   b in one place, so the maintainer's answer, or the study's, changes two numbers. Three traps, each a test:
   - The slice level is y = log h(x0) - Exp(1); accept x where log h(x) >= y. With a strict test a level that rounds to
     log h(x0) never ends the loop. A log h(x0) that is not finite keeps r.
   - log(1 + mu / r) must stand where exp(eta) overflows, as the grid's does through `LogProductSum`: past the safe
     range use max(eta - x, 0) + log1p(exp(-|eta - x|)).
   - Loop over the distinct counts, not 0 to the largest: one count of a million is otherwise a million lgamma an
     evaluation. For r large against the counts, lgamma(c + r) - lgamma(r) - c x loses digits (r from about 1e5): take
     the difference from Stirling's series there.
2. The loops end with probability 1, and keep today's interrupt behavior. The cap of 20 on stepping out takes
   Neal's randomized split, which keeps the step exact.
3. `refreshLatents`: r by the step, then every row marked. On such a sweep each row is drawn by `drawFresh`, which draws again after a close call
   and counts it. Cancel restores r, omega and the marks, as now.
4. Held real sizes: the whole-number tests go from `nbinom()`, `resolveShape`, `stateIsValid`,
   `setNegativeBinomialShape`, `augScalar(shape, whole = TRUE)` (two sites) and `$setModel`, each with its message. Positive,
   finite and under the count limit stay. A state from a grid build is valid as it is.
5. The limit on weighted counts (`refuseWeightedCountsOverCap`) reads the grid's end, 50, where r is drawn: read the
   prior's 1 - 1e-6 quantile instead (138 under exponential(.1), 83 under gamma(2, .2)).
6. The refusal of a count over 1e6 gives as its reason that "the shape grid's count histogram is sized from the largest
   count" (`validateResponseSupport`; again in dbarts.h). That reason goes; the limit stays for its cost: "each unit of a count can
   be a draw on every sweep".
7. Tests. New in tests/cpp: the density against `dnbinom` row by row, with offsets, mask and weights; draws at a fixed eta
   against quadrature at r about .2, 2 and 40 (400,000 draws, the cdf within .005 at 10 points, about 6 standard errors); the traps above; all
   counts 0; a close call forced on a sweep where r moved (`LatentTestSettings::widen`) leaves no row at its old omega; every row
   marked. The pins that name the grid or a whole size move here, not to S2: test-nbinom.R (the refusals of 2.5, in the
   family and in a state; the grid's members), test-shape-channel.R, test-augmentation.R (1.5), test-capi.R (the limit's
   reason), test-frequency-counts-bridge.R (the drawn bound of 50), test-count-cap.R, test-prior-predictive.R. composition-matrix.R pins no refusal of
   a real size (read).
8. The gates that need the grid to run at all: negbin-exact.R by quadrature (300 log-spaced sizes), with a second data
   set drawn at r .4, kept in quick mode, a held .6, and an arm with counts as weights. frequency-exact.R compares a row
   of count w with w rows draw for draw, which holds only where r is whole (one fraction a row, against w): its drawn arm goes, for negbin-exact.R's
   weighted one; the held whole arm stays.
9. feature-matrix.md's row for a real size, in the commit that lifts the refusal.

Mutants for its reviewer: the Jacobian dropped; the prior's rate halved; the mask, the weights or the offset left out of the row
sum; Y unweighted; r stepped after omega instead of before; rows left unmarked; shrinkage toward the wrong end. By the
critique's quadrature on this gate, the first moves the cdf of r by .22 (r 5) and .12 (r .4), the second by .24 and .004,
the offset by .16 and .06, against a tolerance of .025.

**S2. The surface. Tier: R surface. 2 hours, review included.** Files: man/dbartsFamilies.Rd, bart.Rd, dbarts.Rd,
dbartsAugmentation.Rd, samplePriorPredictive.Rd ("from its prior on its grid"); dbartsSampler-class.Rd (the setter; `run()$shape`,
"that sweep's grid draw"; the cost section, whose "whenever its r changes" is now every sweep); `$getShape`'s text in R/dbarts.R; R/plot.R (the trace is no
longer a staircase); comments of R/spec.R; NEWS (reword the one line, add no other).
Nothing to change, read: `predict`, ppd draws, `extract`, `summary` and the log likelihood take r as a double;
saved fits and warm starts hold it as one; `xbart` refuses the family; bartCause passes r to `rnbinom`, with no
whole-number test; stan4bart refuses the family. Proposed text for `shape`: "The size of the negative binomial, as in
dnbinom: the variance is mu + mu^2 / shape. NULL estimates it, under an exponential prior with rate 0.1. A positive number holds it there."

**S3. The other gate scripts, baselines, records. Tier: gate-only (one sonnet review); records, none. 5 hours.**

1. geweke-mc.R's nbinom-r arm: r by `rgamma`; its reference omega by unit draws for the whole part and, for the fraction
   only, a gamma series with the mean of the terms left out added. The script reads `family=nbinom-r` and ignores a bare
   word, so it would run the gaussian arm and pass: make it stop on a word it does not know.
2. sbc.R's nbinom arm: r0 from the prior; the ordinary rank of r alone (the rank of log r is the same number), so its
   functionals stay 3 and no other arm's level moves. The discrete rank and its self-check stay for Student t.
   R = 200, 150 draws, as today (8.5 minutes recorded). It sees r below 1 in about 19 of 200 data sets under exponential(.1), 4 under
   gamma(2, .2): negbin-exact.R's r .4 arm is the gate of that region.
3. negbin-mixing.R: starts of .2 and 50 for 1 and 50; a cell with r0 = .5, n 400. Its limits and false-failure rates were measured on
   the grid, so they are measured again on the new build (14 full runs on fresh engine streams, 100 quick, one core,
   overnight) and its header rewritten.
4. Recovery, run once at the landing and recorded, not kept: r of .1, .3 and .75, n 300, 40 data sets. With negbin-exact.R it is
   the board's "Done when".
5. equivalence.R: only the `nbinom` scenario (300 rows, r 4) moves; the other 56 are bitwise. Re-record it, with the exact gate, SBC
   and the z compare as the oracle in MANIFEST. The bcf and multinomial baselines and the test-reproducibility snapshots
   hold no such fit and do not move.
6. mutation-battery.R: the entries that name the grid's kernel (m61, m62) re-pointed; m93 (rows left unmarked) kept.
7. negative-binomial.md sections 2, 3 and 7, INDEX, the ledger entry, the board item.
8. nbinom-default-study.md, board 45: its candidate C6 is a set of weights on the grid and is rewritten as smooth
   priors, one of them set directly on 1 / sqrt(r).

## Verification

With R_LIBS an absolute path to a private library, mode "shipped" unless said:

| Command | Expected | Size |
|---|---|---|
| `make && ./test_bartcore` in tests/cpp | all ok | minutes |
| `tinytest::test_package("dbarts", lib.loc = lib)` | all pass | one suite |
| `Rscript benchmarks/R/negbin-exact.R` | mean counts within .07, cdf of r within .025 (today's tolerances), at r about 5 and about .4; held 5 and .6; counts as weights | about 1 minute |
| `Rscript benchmarks/R/geweke-mc.R family=nbinom-r` | names the nbinom-r arm; no functional fires | as today |
| `Rscript benchmarks/R/negbin-mixing.R` | passes in three cells | as today, half again |
| `Rscript benchmarks/R/frequency-exact.R` | passes, its drawn nbinom arm gone to negbin-exact.R | as today |
| `Rscript benchmarks/R/sbc.R nbinom 200 150 10` | no flag | 9 minutes |
| `Rscript benchmarks/R/equivalence.R compare` (reference build) | 56 identical; nbinom by z | as today |
| bench-cells.R, nbinom rows, against main | reported, not a gate | maintainer's quiet machine |

The exact check was tried on the trial build in full mode: mean counts within .0014 and the cdf of r within .0027 on the
gate's data; .0053 and .0038 on data with r .4; held .6 within .021 (gamma(2, .1)). Again under exponential(.1): .0013 and .0047, .0026 and .0028. The critique ran its own, with offset, weights, mask
and counts redrawn between sweeps, within .005.

## How it meets boards 45 and 45.1

This first. The study's truths had r floored at 1 so that the model could reach them, and at the floor extra
variance is read as spread of the forest, which is what the prior on k is judged on. Its earlier verdict
(dec-B558, k's default kept) was taken there. dec-B1029 has the study survey and score other packages' priors, and it
already carries a prior on r (C6), so it judges both on data with r below 1, once. For 45.1: dec-B1059 found the k step dear at
large counts because it redraws every row fresh. Where r is estimated every sweep does that already, so the k step adds no fresh
draws; its prices need retaking after S1.

## Evidence

The trials ran on a trial engine, a patch of c4aa6214f that is not the code built here: latent costs, the step alone, the
priors, times, recovery, chains from three starts and the exact check. The laptop ran at load 6 to 60, so times are
ratios, not prices.

## The critique

Blind, 2026-12-26: exact, to be built. Taken: exponential(.1) as a stand-in prior; the
1-in-m rule and the kept recovery arm dropped; the close call; the Geweke command and its reference; one rank for r; the pins moved to S1;
the messages and help it found; the order of work no longer a question. Differs in one figure: it and the times table
above agree at 1.1 for a mean count of 100,000 and r 3, but its worst case, 3.2, is not the worst. With r at 20 and
1,000 rows the ratio was 6.1 at a mean of 10,000. The rule is dropped all the same.
