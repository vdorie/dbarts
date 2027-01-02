# The default prior of a variance forest: a study protocol

Status: written 2026-12-30, before the first full fit (dec-B1141). Nothing of the versions, the list or the rules
changes after that fit; what else is learned goes at the end, with its date.

The study runs on the noise list, `noise-accuracy-1`, and by its rules: [The noise
problems](../../benchmarks/R/evaluation/README.md#the-noise-problems). "Ours" marks a choice with no published source.

## The question

With `variance = TRUE` the model is y = f(x) + s(x) e, and s(x)^2 is a product of 40 trees. Their prior says how large the
noise is and how much it may differ between rows. Today's was not chosen for this model: it is the prior of a
constant sd (3 df, 90 percent below a linear model's residual sd; Chipman and others 2010), split over the trees so that
their product keeps the prior mean of s^2 (Pratola and others 2020, 3.4). We found no published comparison of priors for
such a forest.

With 40 trees the log of a row's s is nearly normal before data. So a prior is two numbers: its center, and the sd of
log s at a row, the **spread**, which the degrees of freedom alone set.

| Spread | df | A row's s, 95 percent, over its center | Published near it |
|---|---|---|---|
| .18 | 16.45 | 1.4 times either way | flexBART .17; DR-BART's advice .17 to .35 |
| .26 | 8.44 | 1.7 | HBART, hbart, nftbart .24; Linero and others 2020 .25 |
| .37 | 4.74 | 2.1 | DR-BART as applied .35; Murray as described .41 |
| **.52** | **3** | 2.8 | **today** |
| .74 | 2.25 | 4.3 | stochtree .75 |
| 1.05 | 2.024 | 7.8 | none; ours |

## 1. The versions

All reach the fit through `gaussian(sigma = chisq(df, quant))`, `sigest` and `k`; no engine code. Before any fit the
spread and center of each were drawn from the package's prior and are those named here.

- **24 priors, today's among them:** the six spreads by four centers. `spread26-lm58` is a spread of .26 centered at .58
  times a linear model's residual sd.
  - `lm26`: .26 times it, Chipman's "aggressive" setting; at spread .52 about `chisq(3, .99)`.
  - `lm58`: .58 times it, today's.
  - `lm100`: 1 times it, ours at most spreads.
  - `sdy`: 1 times the sd of y (stochtree 1, HBART 1.06, flexBART .84). It also starts the chains there.
- **k of 3, 5 and 10 under two priors,** today's (`k3`, `k5`, `k10`) and HBART's (`k3-spread26-sdy` and so on), beside
  the k of 2 of the 24. HBART's authors advise 5 or 10 (3.2). This asks only whether the choice of noise prior depends
  on k: a gain from a larger k may be as large with constant noise.
- **A control,** `default-from-sdy`: today's prior on other seeds, its chains started from the sd of y. It is shown and
  gets no word.

Held: 40 variance trees of the shipped depth, 75 mean trees, the shipped chains and draws. The four yardsticks of the list
run beside.

**Left out.** A level of the noise with a parameter of its own (Linero and others 2020, 3.4) is another model. About two
thirds of a prior's variance of log s is shared by all rows, so a prior that expects little difference between rows is
also sure of the level.

## 2. The pairs

Each of the 29 others with today's prior, and none with each other. A pair has 76 comparisons on the simulated settings:
2,204, held together. That makes an interval 1.26 times as wide as in a study of one pair. The 29 means over the
13 real outcomes are held together apart from these, and so are the 377 single outcomes.

## 3. The hours

**86 core-hours** on `dbarts-x86`, about 22 on the clock with four fits at a time: 31 versions, the control
among them, at 2.7 each and the yardsticks at 3.5. That is from the pilot's seconds and from one fit of each real set and
yardstick, four at a time. A version is 1,500 simulated fits, of which `flat-strong` has 200 by the pilot, and 210 on real
data: 59,630 fits in all.

## 4. Cuts

None.

## 5. What each result leads to

"Better" and "worse" mean detected, by the list's rules for words and for failed fits, and nothing more. No size is a
bar, and there is no word over the whole study (dec-B1104). The report recommends nothing: whether to change the default
is the maintainer's to judge. The list's "two means" are those over the four flat settings and over the four called
`both`, in the error of f, the error of log s and the log score.

| Result | The report says |
|---|---|
| None is better on either mean (`none`) | So, with what the intervals still allow each way; it is not proof that today's prior is best. Every single setting or real outcome where one did better is named |
| One is better on at least one mean, and worse nowhere: the other mean, the 14 settings, the mean over real outcomes, each real outcome (`better`) | It is named as such, with its numbers |
| Several are (`several`) | All are named in the order of the grid, without a ranking |
| One is better on one mean and worse somewhere (`mixed`) | Both amounts, side by side, and where each arises |
| One is worse and nowhere better (`worse`) | So, by how much and where |
| The best lies at an end of the grid | So, and that nothing is known beyond it. On flat noise the narrowest should do best, which proves nothing |
| The order of the two noise priors changes with k | That the answers hold for k of 2 only; choosing k needs a study over all continuous fits |

Wherever a version is named as better, the report says that 29 were tried: the largest gain seen is likely flattered by
chance. For each pair it gives the largest gain and the largest loss that the intervals still allow, on the two means, over
the real outcomes and in the setting where the loss could be largest.

**The order of reading.** First each measure as a curve over the spread, a line for each center, on the two means; then in
all 14 settings by how much their noise truly varies (sd of log s: 0; `linked` .15, `mild` .24, `steps` .35, `both` and
`tied` .49, `one` .58, `falling` .64). Then the same with simulation error taken out, the real outcomes, k, and time, chains and
failures.

**Simulation error.** From each squared error of f and of log s its `f.chain.var` or `sd.chain.var` is taken, and the
ratio of two versions' means over data sets is given with Fieller's interval beside the plain comparison (ours). The
words come from the plain one; where the two differ the report says that the sampler may be the cause. An error that all
chains share stays in.

**Real outcomes** (dec-B1105): the mean difference in log score over the 13, the signed ranks beside it, every outcome shown. A few
extreme rows can lead: in a trial with simple forecasts, without BART, a noise sd made 10 percent too large was worse on 10 of the 13,
yet the mean leaned its way (.05, interval -.04 to .15).

## What was known before

- dec-B597: one probe at 40 rows, 2 df worse than 3.
- Our study of the starting sigma, constant noise: the prior's scale matters at 200 rows, hardly at 1,000.
- A survey of ours guessed that 10 df at the linear model's sd would win.
- Whoever set the grid knew the list's true values, and left the grid alone when the list was revised; published values
  fix all of it but the spread of 1.05 and the center `lm100`. The list's makers did not know what would be compared.
- 14 fits were timed, with no error or coverage seen, but in one `flat-strong` set today's prior put s about 14 percent low.
- The pilot, today's prior against itself: half-widths alone.
- A quick run of today's prior, the control, `spread18-lm26` and `spread105-sdy`, to see that all works: its failures and
  seconds. Its scores were not read.

## The case against

- In 7 of the 10 settings whose noise varies the true sd of log s is .49 to .64, more than today's prior expects between
  rows (.22 to .44, 95 percent). In `both` f makes .14 of the variance of y. The two means favor a narrow
  prior and a wide one by design, and a gain on one with a loss on the other is a likely end. What lies between rests on `linked`,
  `mild` and `steps`.
- Few rows are covered by `flat-200`, `both-200` and `steps` (250), none with mild noise.
- One setting can blur a mean. If the log score breaks down at 200 rows or with 60 predictors, as that of splines did in the
  list's trials, the errors of f and of log s must be read in place of its means.
- Nobody knows how often users' noise is flat, so no list can settle that trade.

## The build and the runs

One build for all: dbarts at 00cff3e4b, compiled by R 4.6.1's own flags on `dbarts-x86` (`buildInfo()` mode "shipped"),
as for the list's cost table.

**The pilot,** run once on 2026-12-30, 700 fits, none failed: at 100 data sets `flat-strong` would have a half-width of 5.1
percent in the error of log s, over the list's bar of 5, and so gets 200. Elsewhere the widest was 1.9 percent in an error and
.0084 in the log score. That is a floor, from the sampler's own chance, and for one pair; over 29 pairs it is 1.26 times as wide.

    Rscript run.R run size=noise-accuracy-1/full question=noise-prior processes=4
    Rscript run.R report size=noise-accuracy-1/full question=noise-prior
