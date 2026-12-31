# large-totals: count and binomial fits that keep up at any size

Status: BUILT 2026-12-30 on branch large-totals-s5, S0 to S6 in, not landed (dec-B1128; calls in dec-A781 and dec-A790). What was built
otherwise than planned is under [As built](#as-built). The method and its proofs are in [large-totals.md](../design/large-totals.md). The
trial named here is a small BART in C++ written for it, outside the tree, as the dossier of failing cells is.

agent: opus for S1, S2, S4 and the one review with mutants of each; sonnet for S0, S3, S5, S6 and their reviews.
rng: POSTERIOR-CHANGING gates throughout, though the posterior is the same one: fits whose rows all have a total
under the threshold N0 draw as today to the bit; any other binomial, weighted logistic, negative binomial or
multinomial fit draws anew.
window: before 1.0-0 (dec-B1128). One branch, merged once, when S0 to S6 are green.
budget: about 4,000 written lines and 4,300 removed, besides a generated table; 66 agent-hours as planned, 99 to 112
at the usual overrun ([Hours](#hours)). Compute: about 15 core-hours of local gates.

## Goal

A user writes the call written today, on counts, trials or weights of any size, and gets the right posterior. A
sweep takes less than twice a Gaussian fit's over as many rows, whatever the size of the counts, and the chain no
longer stalls as they grow. No argument, no warning and no limit goes with it.

## Context

The total of a row, N, is y + r for a negative binomial count, the trials for a binomial or multinomial one, each
times the row's count weight. Today every row's latent is Polya-Gamma
([`PolyaGammaRows`](../../src/bartcore/pgrows.hpp)). Two things go wrong as N grows: the chain hardly moves where
the odds are far from 1, and a draw takes about 50 ns times N where they are near 1. Today's default fits of counts
of size 5 covered the truth at 94, 33, 11 and 4 percent of rows at means of 1e4 to 1e7 (the dossier).

The method and its proofs are in [large-totals.md](../design/large-totals.md). In short, a row with N
of N0 or more:

1. takes a gamma latent, "up" or "down", whichever of successes and failures its own data and the data as a whole
   make rarer;
2. draws a Poisson number that says how large its rate is, so that nothing is learned from the burn-in and nothing
   is carried between sweeps;
3. reads a table of normal mixtures there, draws which normal, and hands the trees a response and a weight as every
   row does.

Then the trees of a forest are drawn in order and the whole sweep, a *block*, is kept or put back by one ratio over
those rows. After a sweep that is put back the next ones run the other way, last tree to first, until one is refused
again. That makes it exact; in one fixed direction it is not.

Where it goes in [`Chain::runSweeps`](../../src/bartcore/chain.hpp): 1 to 3 inside
`ResponseModel::refreshLatents`, after the shape's draw; the direction, the copy and the ratio around the tree loop.
Outside, as they are ([What an undone sweep puts back](../design/large-totals.md#what-an-undone-sweep-puts-back)): the shape's draw, the collapsed rescaling and the level shift before
the blocks; `afterCombine`, `drawForestK` and `dart.update` after them.

What the trial showed (a BART of its own, not the engine): at 75 trees, in every kind of data
tried, about 1 sweep in 100 at most is refused at 200 and 1,000 rows; at 10,000 and 100,000 2 or 3, and up to 5
where a held shape does not fit the counts; the ratio, computed before and after the trees in plain code, took 24
percent of the trees' time at 200 rows and 37 at 10,000 (the draw of the normals knows the first already, so half
should do in the engine); the step and the turning together cost 2 percent of the effective draws; the answer is
that of Polya-Gamma on five small problems. Against a Gaussian fit of rows that say as much about the surface, there
are .15 to .96 times as many effective draws, .36 in the middle, and the coverage is the same (200 rows, 21 kinds of
data: .976 and .976). **Not known until S2**: all of it in the engine.

## Decision

**Question.** Does the exact step work on a whole forest, and what is the least the method can be?
**Recommendation:** build it as above. **What would change it:** in S2, more than 1 sweep in 10 refused in any cell
of the dossier at 10,000 rows, or a referee's fault in the proofs. The way back is the same latents without the step,
which the ruling (dec-B592) would keep from being a default.

### For the maintainer: what a user sees

- **M1. `getLatents()` on such a row.** The help says it returns "the values the last sweep's trees were drawn
  from", one Polya-Gamma precision a row. A gamma row has none. *Recommended:* when asked, and only then, draw the
  row's Polya-Gamma precision at the fit as it stands. Code that conditions on it stays exact ([Reading the latents](../design/large-totals.md#reading-the-latents)) and reads as before. The help says so in one sentence. The read costs 50 ns times N a row where the odds are
  near 1: 50 ms at a million, a minute at a billion. *Alternatives:* refuse the method on fits with such rows
  (breaks working code for no reason it can see); return the normal's precision (code that conditions on it would be
  wrong without a sign).
- **M2. `freshLatentsAfterChange` and `getLatentStepCounts()`.** With N0 at or under 1,000 no sampler takes the
  accept-or-keep step, the one thing the argument governs. *Recommended:* take out the argument, the method, and the
  two pages of help on when it is safe to turn the draws off (S5). Neither is in 0.9-34. *Alternative:* leave the
  argument with nothing to do, or keep the step for a total between 1,000 and 1e6 at odds near 1, where it gives 1.4
  times the effective draws a sweep. By the help's figures a step takes about 45 microseconds a row; in the trial
  the row's trees, gamma latent and ratio took about 1.
- **M3. The end of the held shape.** Branch large-counts refuses one above 1e15, since Polya-Gamma's response y - r
  loses the count to rounding there. The gamma form never takes that difference. *Recommended:* accept any positive
  finite shape; S5 shows 1e18 and 1e300 give the Poisson fit. A *drawn* shape's prior still needs an end for its
  slice: 1e15, as on the branch. *Alternative:* keep the refusal.
- **M4. Slices S4 and S5 of docs/plans/approximate-draws.md** (approximate draws by choice; a warning of long
  sweeps). Their case was the time of large totals, and it is gone. *Recommended:* close them. *Alternative:* keep
  them open for `dbartsDrawLatents()`, whose time still grows with the shape.
- **M5. The two board items** (357087839, 357087913) wait for S2's measurements, as you ruled.
- **M6. Fits with forest weights** (`setForestWeights`; [Several forests, and weights](../design/large-totals.md#several-forests-and-weights)). *Turned round 2026-12-30 (the
  coordinator, on finding 3 of S4's review).* With any weight but 1 the forests are drawn from conditionals of
  different joint distributions, and there is no posterior to be exact for, today or after this. While any forest
  weight is not 1, every row of the fit keeps Polya-Gamma, drawn afresh every sweep, whatever its total and its own
  weight, and a large total costs what it did (50 ns times N a row). Once every weight is 1 again the rows of large
  totals take the new latents again. Reasons: dec-A665's call 25 says the same of the latents' step; what the fit
  settles at turned on the latents (an sd of a log-odds .152 for .205 in a cell whose weighted forest reads no row,
  S4's review); one rule is less to explain. *Before:* only a row that some forest gave a weight other than 0 or 1
  kept Polya-Gamma, and a row of weight 0 in a forest was left out of that forest's ratio. *Not taken:* every row
  takes the new latent, its factor raised to the power of its weight in that forest's ratio (fast at any total;
  moves the most).

### Calls made here

- **One threshold, on N alone**, in place of a price for each kind of latent a row. Alternative: compare the three
  at the row's own rate and the data's; it keeps Polya-Gamma at large N and odds near 1, where that moves 1.4 to 1.6
  times faster a sweep but takes 50 ns times N a row, some 90 times what the row's trees take at N = 1,000; and it
  needs a second rule for the time.
- **N0 between 40 and 200, set in S2 by effective draws a second.** In the trial gamma rows need 2.5 times the
  sweeps at N near 30 and 40, 1.9 at 100, 1.4 to 1.6 at 300 to 2,000, and a Polya-Gamma draw at odds near 1 takes
  the time of a sweep's 75 trees for that row at N near 11. By that arithmetic the two meet near 40. A higher N0
  leaves more fits' draws as they are. Alternative: fix 200 now, and leave fits with totals of 50 to 200 up to 3
  times slower than they could be.
- **The step on whole sweeps of a forest's trees.** Alternatives tried: tree by tree (exact in any order unless a
  tree is monotone, 7 to 8 times the trees' own time on top of it, frees no stuck chain); on the latents instead of
  the forest (the latents would have to carry the whole error, row by row, and the only exact form found is
  Polya-Gamma itself); no step, a finer table (the bias goes under what can be seen, but no finite table is exact).
- **Turning round after a refusal**, for one flag a forest in the state. Alternative: a coin for the direction at
  every sweep, nothing to save and a shorter proof, at 18 percent of the effective draws in the trial (standard
  error 1). A shuffle costs a list besides.
- **No Polya-Gamma sweeps as a safety net.** They would cost most at the totals this is for. Two step limits by a
  coin did as well (30 of 30 far starts freed).
- **Rare 0/1 outcomes: out.** At N = 1 the gamma latent needs 10 to 20 times its shape in precision, more than
  Polya-Gamma's quarter, so it would be slower. They keep today's latent and draws.
- **Hurdle: nothing to do.** Its parts are a probit fit and a Gaussian fit (docs/design/hurdle.md). **Discrete-time
  hazard:** logistic rows; covered where their weights are counts.
- **`dbartsDrawLatents()` and `dbartsWorkingResponse()`: as they are.** They give one precision a row to code with
  its own likelihood step, know no table, and are exact at any size, slowly. The help says the time.
- **The C interface:** `dbarts_sampler_getLatents` and the draw's `latents` do what M1 says; no signature changes.

## Constraints

- The step runs from the first sweep. The engine is not told of a burn-in and does not ask.
- Any fit all of whose totals are under N0 draws as today, to the bit: no coin is thrown and nothing is copied in a
  sweep with no gamma row.
- No draw may read the current fit, a forest's direction, or whether or how often a sweep was refused, to choose a
  latent, a center or a limit ([Two rules on what a choice may read](../design/large-totals.md#two-rules-on-what-a-choice-may-read)). The code that chooses is handed the data, the forests'
  weights, N, r, m and a coin, and nothing else, so that it cannot.
- No caller may see a direction or a refusal: neither has an accessor in R or C, and the state's documentation does
  not offer the direction as something to read. S2's counts of refusals are for tests, through the hook.
- N0 stays under 1,000, where the accept-or-keep step begins, for as long as that step exists (S5).
- The latents' code takes no R type; the table is generated by a script in the tree and checked in.
- Out of scope: other links; a zero-truncated count; the evaluation suite.
- Frozen elsewhere: `dbarts.h` signatures; the state format moves once, in S3.

## Steps

**S0. The base. Neutral for every fit main takes.** Rebase the branch large-counts and keep, from it:
counts, trials and weights of any size at every door, with their tests; the end of a drawn shape at 1e15 and
`productsEnd`; the ranges in negbin-exact.R and sbc.R. Take out before anything lands: the warning
(`dbartsLongSweepWarning`, `latentUnits`, `expectedUnits`, `SweepWork`, the clock in host.hpp), "Large counts" in
dbartsFamilies.Rd, the sentence in NEWS, the warning's tests. Its baseline stays if the compare is identical
without the warning.

**S1. The row, alone. Neutral: nothing calls it.**
1. The table: script benchmarks/R/log-gamma-mixture.R; generated header; the coarsest grid that
   keeps the trial's errors.
2. A class beside `PolyaGammaRows`: the choice, x, m, a, kappa, the label, response and weight out; log(f/g) at a
   fit given later.
   *Correction, 2026-12-29:* a = 3 max(m, 1/2), least 1.5 ([The latents of a row](../design/large-totals.md#the-latents-of-a-row)), and the table
   runs from 1.5 up; so do the checks of log f and log g in 3.
3. tests/cpp: each draw against quadrature (x, m, the label); the sum over m and x of the kernels against the
   likelihood (1); one row under a normal prior against quadrature, with the good and the bad
   table; log f and log g against 200-digit values at a from .05 to 1e15; no infinite or missing value for y of 0 to
   1e15 and r of 1e-6 to 1e300. Check: `cd tests/cpp && make && ./test_bartcore gammarows`.

**S2. One forest. Changes draws.** Negative binomial, binomial and logistic with count weights; constant, linear and
monotone leaves.
1. `Chain::runSweeps`: the block around the tree loop. (`growForestFromRoot` starts a chain and is no block: it
   draws the latents and takes no step.) The copy is made after `drawLevelShift`, which a refusal does not undo. A
   refusal puts back everything the loop writes: trees with their rows and masks, leaf values, fits, the linear
   leaves' records; and it *takes again* `kSumSquaredParams` and `kNumLeaves` over the leaves that stand, by the
   rule of `sampleParametersAndSetFits`, their last values being from before the rescaling and the level shift. The
   random number generator is not put back. Saved trees and test fits are written after the decision.
2. A stop (`CountCanceled`) or a failed allocation inside the block goes back to the copy, the direction unchanged
   and the generator where it is, allocating nothing; blocks already decided stand. Outside a block
   `settleAfterAllocationFailure` is as now.
3. The direction, one flag a forest, thrown at its first sweep with a gamma row, and the loop backward. Backward, a
   monotone tree first draws all its leaves in the reverse of `bottoms`' order, then makes its move and
   `maintainMonotoneLeafStore`'s draw of the leaves it touched ([The block: a sweep, kept or undone](../design/large-totals.md#the-block-a-sweep-kept-or-undone)).
4. log W by log-sum-exp; a ratio that is not a number refuses.
5. The rows wired into `NBResponse` and `LogisticResponse`; weight 0 and the mask leave a row out of the latents and
   the ratio; a row that comes back under N0 as r moves is drawn afresh, never stepped.
6. A test hook (beside `setLatentTestSettings`): N0, and a table made bad on purpose, one normal shifted so that 6
   to 8 sweeps in 10 are refused. Without it no gate can see a fault in the step, since it refuses so seldom. Every
   exact gate below takes it as an argument.
7. Measure in the engine: refusals, time and effective draws in the dossier's cells at 200, 1,000 and 10,000 rows,
   and (added 2026-12-29) at 10,000 rows in three more: counts of shape .05 and of shape .1, and 1e6 trials at 1e-7.
   The dossier's least shape is .5, and at these the least center of 1.5 changes most what is kept: in the reviewer's
   block model of 10,000 rows .98 to .99 where .63 to .76 were at shape .05, and .91 to .94 where .77 were at 1e-7.
   At 1,000 rows of shape .05 and .1 (added 2026-12-29) measure the effective draws of the forest's mean fit as well
   as those of the rows' fits: with the new center the reviewer's shared level alone had .72 to .86 of the effective
   draws at up to 1,000 rows, and as many as before at 10,000.
   Set by it the three constants that change speed and nothing else: N0, the share c of the Poisson number (1/2; a
   row is held 1 + c times as tightly as need be) and the number of normals (10 to 16; 1.4 to 1.8 times). Stop and
   report if the decision's bound is passed.

**S3. Reading and saving. Changes what a read returns on such rows.** `getLatents()`, the draw's `latents` and
`dbarts_sampler_getLatents` by M1: `drawFresh`, never a step from a stored value, at the fit after every block and
shift, with the r the sweep used. The seed for it is a number drawn from the chain's generator for this alone, at
the end of a sweep that had a gamma row and of no other, so that other fits keep their bits. It is never a copy of
the generator's state, which would give a caller the numbers that next draw r and the latents. The first read after
a sweep makes the draw; it is kept until the next sweep, so that two reads agree, and the seed is then moved on, so
that its numbers serve no second draw at a fit that the first has changed. A read moves no later draw of the chain.
The state saves the seed and each forest's direction, and not the latents. Tests: two reads agree; a run is the same
whether read or not; save, restore and go on gives the same draws, with the bad table so that directions have
turned; the numbers of a read are not those the chain draws next (tests/cpp).

**S4. Several forests. Changes draws.** Multinomial: rows in `MultinomialForestCombiner::drawForestGlue`, a block
for each category closed before the next begins. Forests with amplitudes over a logistic response: a block and a
direction for each forest, and in `drawAmplitudes` a block for *each forest's* amplitudes, with its own ratio and no
direction, that forest's `prior.variance` drawn after its decision. The ratio before a block is taken at the fit the
last block left. *From 2026-12-30:* while any forest weight is not 1 no row takes the new latents, whatever its total
(M6). Every row that takes them is in every block's ratio: one that `formForestResponse` leaves out of a forest's
trees, its multiplier taken as 0, has the same log-odds at the block's end as at its start, and adds nothing.

**S5. What is no longer needed. Neutral.** By M2: pgstep.hpp, the marks and their setters' calls,
`freshLatentsAfterChange`, `getLatentStepCounts`, the help on turning fresh draws off, and what of pgdensity.hpp
only the step used. By M3: the shape's refusal. Tests of these go (tests/cpp/test_marks.cpp, test_pgstep.cpp and
test_pgfreed.cpp, test-fresh-latents-after-change.R, fresh-latents-exact.R: with pgstep.hpp some 3,500 lines), after
a look for what in them guards something else. The arms of sbc.R, geweke-mc.R, logistic-reference.R,
multinomial-exact.R and composition-matrix.R that name the argument lose it. dbarts.h does not name it. bartCause
names it in one list, on its branch group-assigned (R/argParse.R), and is fixed in the same step; stan4bart and
treatSens do not.

**S6. Gates, baselines, words.** The arms and scenarios under Verification into the scripts and workflows; the claims
as docs/design/large-totals.md, and negative-binomial.md, approximate-draws.md, architecture.md and
feature-matrix.md brought into line; help: one sentence on how large totals are drawn and that their number does not
matter to the time; NEWS: counts, trials and weights of any size, as fast as small ones.

A referee passes the claims as they now stand before S2 starts; S0 and S1 need not wait.

## Verification

Seeds, tolerances and method of the arms there now stand as they are; none is widened.

**Exactness.** Each script has its truth from a quadrature or an enumeration that shares no code with the sampler.
Each arm runs with N0 set to 1 and the bad table, unless it says otherwise, for as many draws as its script's
tolerance needs at the kept share.

| what must be right | the smallest gate that sees it |
|---|---|
| r drawn, and held far from the counts | negbin-exact.R: size 5, mean 500, r drawn; mean 20, r held at 1e6; both with the good table too. All its arms with the hook are judged by the mean of the log mean, by z from batch means against 4: the script's tolerance of .07 on a mean count is too blunt at means of 1.5 and 4 and out of reach at 500 |
| Polya-Gamma and gamma rows in one fit, r carrying rows across N0 | negbin-exact.R, r drawn: N0 at the middle of the rows' y + r |
| every kind of move, at any depth, in a block | logistic-reference.R, binomial rows: one arm with all five moves on (one tree of up to three cuts). Each move by itself is as now, with its own balance gate; the block does not enter it |
| linear leaves | linear-exact.R: one arm of binomial rows, the leaf's two values by quadrature |
| monotone leaves, the backward order | monotone-reference.R: both parts with binomial rows; part (b) has three leaves |
| k and its sums; the collapsed rescaling; offsets, mask, count weights; two forests with one k | probit-k-scale-exact.R logistic: its arms mixed, offset, mask, counts, shared |
| a forest's trees forward and back | logistic-reference.R: a new arm of three one-leaf trees over a constant predictor, binomial, the truth an integral in one dimension |
| the running residual and the total fit in a sweep back | tests/cpp, three trees of each kind of leaf (constant, linear, monotone): both are what the trees themselves give. The exact gates of linear and monotone leaves have one tree |
| the level shift's place in the sweep; a caller on the likelihood, or on the latents | level-shift-exact.R logistic, logistic-latent |
| a caller's step on `getLatents()`, k drawn | outer-step-exact.R: its logistic conditional arm |
| categories, offsets, grouped counts, the common shift; a direction for each forest | multinomial-exact.R: arms 5 (50 one-leaf trees a category), 6, 7; tests/cpp: a refusal in forest 2 turns that forest's direction alone |
| labels kept across blocks, one forest's amplitudes | bcf-latent-exact.R: the aggregated logistic arm, in mode 1 as now and in modes 2a and 2b |
| two forests' amplitudes, a step each | bcf-latent-exact.R: a new mode with both drawn, the truth by importance sampling as level-shift-exact.R's |
| forest weights | tests/cpp and test-large-totals.R (2026-12-30): with one weight of 0 or .5 every row has a new Polya-Gamma latent every sweep and the draws are, to the bit, those of a sampler whose rows take no other; with the weights back at 1 the blocks come back. There is no posterior to hold them to |
| a stopped run, a failed allocation | tests/cpp: a stop inside a monotone count and a throw at a middle tree leave the state of the block's start, byte for byte, direction included and generator left out |
| a saved direction | S3's test of save, restore and go on |
| dart() | nothing new: its weights and concentration are drawn from counts taken off the trees after the decision (`countVariableUses`), so no refused tree can reach them; a debug check in tests/cpp holds the counts to the standing trees |

**The gates see the faults.** Each fault is an entry of mutation-battery.R with the arm named as its killer; an arm
that lets it pass is made longer, or given a worse table, until it does not. Sizes in brackets are from small copies
of the arm, not from the arm.

| fault | must fail |
|---|---|
| always forward; no turn after a refusal | logistic-reference.R, the arm of three one-leaf trees (.5 to .6 sds); multinomial-exact.R arm 5 (.7 to .9). One tree of plain leaves cannot see it |
| a refusal in one forest turns another's direction; a residual wrong in a sweep back | tests/cpp |
| always kept | negbin-exact.R |
| a refusal that leaves k's sums, or puts back their last values | probit-k-scale-exact.R logistic |
| a refusal that leaves the fits | negbin-exact.R |
| the level shift undone with the trees | tests/cpp: after a refusal the leaves are those right after the shift. (No gate on the fit sees it: it moves only the split between trees, and through it k) |
| the generator put back with the trees | tests/cpp: after a refusal it stands where the proposal and its coin left it |
| a ratio taken at a fit older than the last block's | bcf-latent-exact.R, modes 2a and 2b |
| a masked row, or one of weight 0, left in the ratio | probit-k-scale-exact.R logistic, its mask arm; tests/cpp |
| a stop that keeps the trees drawn so far | tests/cpp |
| a monotone tree back: its move first; its leaves not reversed | monotone-reference.R |
| one step for both forests' amplitudes | bcf-latent-exact.R, the new mode |
| `getLatents()` by a step from the last value | level-shift-exact.R logistic-latent, the mutant forcing the step at every shape, and a lazy one, as probit-k-scale-exact.R does: the engine's own begins at 1,000 |
| the seed of a read a copy of the generator's state | tests/cpp (S3) |
| up or down by the direction (.09 to .20 sds), or by the last refusal (.02 to .06) | negbin-exact.R, its arm of small counts under a held shape with the hook, run until its error is .004 sds |
| the center, or up or down, by the current fit | tests/cpp, on one row (S1): .06 to .64 sds off against .002 of error (the trial's). From 2026-12-29 S1's suite plants the direction alone; the center is entry m105 of mutation-battery.R, since the class takes nothing by which a center could follow the fit. On whole forests a center so chosen was off by .025 sds against .015 of error in one problem of the trial and .11 against .04 in the other, too little to rest a gate on |

**The rest.**

| gate | what is added | why that size | passes when |
|---|---|---|---|
| joint distribution (`geweke-mc.R`) | `family=nbinom-large`, `family=binomial-large`: N 200 to 1e6, bad table in half | 10,000 chains, as now: sees a rank ecdf off by .017 | inside the band |
| calibration (`sbc.R`) | arms for a count of mean about 1e4 and for 1e4 trials at rates near .01 | 200 data sets x 150 draws, as nbinom's: the band is .14 | no flag; the band is recomputed for the larger number of arms |
| the dossier's cells, engine, shipped defaults | 18 cells x 10 data sets at 200 rows, 3 at 1,000, 1 at 10,000; and the three cells of S2's step 7 at 10,000 (added 2026-12-29) | 10 sets put the sd of a coverage near .01; the failures to be excluded are .04 to .33 | against Gaussian fits to the same surface with noise to match: coverage within .03, and the share of their effective draws at least two thirds of the trial's in the same cell (from .15, counts of size .5, to .96); refusals under .1 |
| no loss of speed (`bench-sampler.R compare`, quiet machine, the maintainer's run) | nothing: nbinom, logistic, multinomial cells are all under N0 | as now | as now |
| speed gained | cells: Poisson counts of mean 3,000; 1e6 trials at 1e-3; 1e6 trials at .3 | the first took 466 s on main | a sweep under twice the Gaussian fit's |
| far starts | `setResponse` from mean 60 to 6,000 under a held shape of 1e6, counts of size .5 | the case that stayed stuck in the trial with one step limit | at the new data within 1,000 sweeps, 10 of 10 |

**Baselines.** equivalence.R: with N0 at 100 or more, of 61 scenarios only `wtlogisticstep` (weights 300 to 600) has
totals over it; it is recorded again and compared by z with the one before; two scenarios are new (counts of mean
1e4; 1,000 trials). The other 60 must be identical. multinomial-equivalence.R: totals to 60, so all identical, one
new. (At an N0 of 40 `k3trials` there moves too, and S2 looks for others.) The four snapshot files: identical. S1
and S5: everything identical.

Commands at each slice: `tools/local-checks.sh <library>`; `cd tests/cpp && make && ./test_bartcore`; for S2, S3 and
S4 the exact gates above, each with the slice that builds what it holds, and `Rscript benchmarks/R/equivalence.R
compare benchmarks/baselines/<current>.rds`.

## Hours

From docs/plans/approximate-draws.md, the same part of the engine: S2 was sized at 1,960 written lines and 30.5
agent-hours and S2a at 420 and 6.5, so about 15.5 hours a thousand lines, reviews in; S1 there took 1.7 times its
lines, and other plans say 1.5 to 2.

| slice | lines written (code / tests and scripts) | removed | hours |
|---|---|---|---|
| S0 the base | 100 / 50, besides the branch's | 700 | 4 |
| S1 the row | 350 / 450, and the table | 0 | 12 |
| S2 one forest | 560 / 670 | 50 | 19 |
| S3 reading and saving | 140 / 210 | 40 | 5.5 |
| S4 several forests | 240 / 370 | 0 | 9.5 |
| S5 what goes | 50 / 100 | 3,500 | 8 |
| S6 gates and words | 0 / 700 | 0 | 8 |
| **sum** | 4,000 | 4,300 | **66** |

At 1.5 to 1.7 times, 99 to 112 hours. Besides: the referees of the claims and the answers to them, 3 to 5 hours, as
the bound of that plan was sized. S0 and S5 are guesses at removals, for which no landed slice was found to compare.

## Not verified

- The engine: no line of it was changed. Times are from a small BART in C++ whose ratio is not vectorized.
- Linear and monotone leaves, amplitudes, dart(), offsets, weights and a stopped run were not in the trial; their
  parts of the claims rest on proof, and on small matrices written out for monotone leaves and amplitudes.
  Multinomial was, at 30 rows, and at 200.
- That each fault fails the arm named for it is expected from small copies and the matrices, not yet seen.
- Far starts were looked at with 200 rows only.
- Rows that each say very much (a count of 3,000) covered .775 at 10,000 rows after 500 sweeps of burn-in in the
  trial. The Gaussian fit to match covered .775 too: slow trees, not this method; the engine's own moves may do
  better or worse.
- Whether two step limits free every chain is an observation, not a theorem; that the chain gets there in the end is
  one.

## As built

- **N0 is 100**, the share c of the Poisson number 1/2, the normals ten from a center of 12 up and sixteen below, with a continuous part at
  the least center ([The left tail](../design/large-totals.md#the-left-tail)), which the plan did not have.
- **S5 took out more than planned:** with the accept-or-keep step went the density its ratio was computed by, whose last other use was a rejection
  draw's undecided try. Such a try is now drawn again and counted
  ([How exact it is](../design/approximate-draws.md#how-exact-it-is)).
- **k under a half-t prior** came to main while this was built. It is drawn after the decision, from the sums over the leaves that stand, as
  under a chi prior; `probit-k-scale-exact.R` has a `large` arm for it.
- **A block that begins with every leaf value of its forest at 0 is kept**
  ([The block: a sweep, kept or undone](../design/large-totals.md#the-block-a-sweep-kept-or-undone)), so that the proof of convergence holds from a fit's start under any
  proper prior on k. The plan did not have it.
- **Verification, where each is.** The exact gates and their faults: the `large` arms of the scripts named and entries of
  mutation-battery.R. The joint distribution and the calibration: `geweke-mc.R` and `sbc.R`, in sbc.yaml. The joint test ranks no Polya-Gamma
  latent of such rows, whose draw takes a time in proportion to the total. Far starts: test-large-totals.R. The dossier's cells and the
  times: a study run once, its results in [What was measured](../design/large-totals.md#what-was-measured).
