**Verdict: the claim holds, and the failure is wider than stated.** Where the accept-or-keep step runs, the rule "marked rows drawn fresh, unmarked rows stepped" is not invariant when the outer step reads the latents and the set of marked rows depends on them. The pseudo-prior membership route fails there. So does the documented "exact when it updates its own unknowns from their conditional given the latents", for any setter whose changed rows depend on the latents. Membership with the latents integrated out stays exact, and so do outer steps that do not read the latents.

One case the claim does not name: a setter that marks every row (setOffset, setResponse, setData, setState, setForestBasis, setModel) also fails when *whether the caller calls it* depends on the latents. The usual example is a Metropolis-Hastings outer step that calls setOffset only when it accepts.

## 1. The argument (my own derivation)

**Setup.** At the start of a cycle the state is (phi, theta, omega) drawn from Pi. Every row in the fit was drawn last sweep, so its mark is clear, and out rows are always marked. The marks are therefore a function of the state.

- The outer step draws phi' from a kernel that keeps Pi(phi | theta, omega) (contract C).
- The setter marks a set M of rows: the changed rows for setActiveRows, setWeights and setPredictor (chain.hpp: setActiveRows marks the rows the mask leaves out, setWeights the rows whose weight differs, rebuildFitsFromParameters the rows whose fit moved), or every row when it is called.
- Row i is then drawn fresh if marked. Otherwise it takes the step R_i, which keeps PG_i = PG(b_i, psi_i) at phi'.

**Where it fails.** After a contract-C step, (phi', theta, omega) has distribution Pi. But M depends on the old phi, or on whether the proposal was accepted, and that depends on omega_i given (phi', theta, omega_-i). Row i's output distribution is:

PG_i + P(M_i = 0) (q_i R_i - PG_i), where q_i(x) is proportional to PG_i(x) P(M_i = 0 | x).

This is zero only if the step R_i carries q_i back to PG_i in one step. That fails in general.

- For the lazy step R = eps I + (1 - eps) fresh, the error is eps P(M_i = 0) (q_i - PG_i). It is nonzero whenever P(M_i = 0 | x) varies with x.
- In the pseudo-prior route, a row that stays in is unmarked, and P(stays | omega_i) contains exp(-omega_i psi_i^2 / 2). So the stepped rows are a selection on their own latent whenever psi_i is not 0.
- The theorems' "chosen by anything except omega (marks, ...)" is exactly the hypothesis that fails.

**What stays exact:**
- Every row drawn fresh, or every row stepped.
- Marks that are independent of omega_i given the new state, for example a setter called every iteration that marks every row.
- Contract I (thm:setters(b)). There M is a function of (phi, phi', theta), phi' does not depend on omega, and unmarked rows keep their factor. I checked this proof and it holds.

**Own counterexamples** (all in scratch/apx-marks-ref/, all run by me):

- **referee4-own-pseudo-pg.R.** One logistic row, real PG(1, psi) density on a 6,000-point grid, so the chain is exact and finite-state. Pseudo-prior Gibbs membership with the help's log odds, then the engine's rule.
  - With an independence-MH step from a moment-matched gamma, the one-cycle TV error is 5e-4 to 3e-3, for example E[omega | in] moves from 0.1904 to 0.1889 at psi 2.
  - The lazy step matches its closed form exactly.
  - The all-fresh and all-step controls come out at 2e-14.
- **referee4-own-mh-accept.R.** A latent-reading MH step on a global phi; setOffset is called only on acceptance. Over 1,000 random toys the stationary TV has median 0.073 and max 0.57. Calling setOffset every time, or stepping every row, is exact (1e-14).
- **referee4-engine-pseudo.R, against the real engine.** Library scratch/libs/apx-s3, mode shipped, built 11:38, after the branch's last src commit at 11:32. The help's route on 12 rows at b = 4, with the step forced and made lazy (test-only stepKeep 0.9) to bring the effect into view; 160,000 iterations, seed 21.
  - Contract C: the built rule gives P(in) 0.2601 against 0.2220 for the same chain with every row marked each iteration, each with batch-means se about 0.0012 (z about 22). A second seed gave 0.261 against 0.223.
  - Contract I control: 0.5521 against 0.5496 (z about 1.5).
  - This is Monte Carlo, not an exact posterior.

## 2. The four toys

I ran all four with `Rscript --vanilla`; their printed numbers reproduce. Each models the engine's rule as built:
- out rows are marked on every mask call and keep their latent;
- a returning row keeps its mark and is drawn fresh;
- a staying row is unmarked and stepped;
- a mark clears when the row is drawn.

Their step is an independence MH step, as pgstep.hpp's is.

| Toy | Result | Follows? |
|---|---|---|
| referee3-toy-marks.R | marks rule TV 0.00274; all-step and all-fresh 0 | Yes |
| referee3-toy-marks-random.R | max 0.495, median 0.0089; the lazy step's error falls linearly with eps | Yes |
| referee3-toy-setter.R | changed-row marks under a Gibbs phi step: max 0.357, median 0.017 | Yes |
| referee3-toy-int.R | contract I with marks exact (1e-16); stepping the entering row gives 6.2e-3, which is thm:setters(c) | Yes |

Three notes on the toys:
- **Comment, not a defect.** referee3-toy-marks.R says "fresh: whole shapes". Since dec-B954 it should say "shapes below the step region, whole or fractional".
- **Magnitudes.** The big toy errors come from crude 2- and 3-state proposals. They are not the engine's size. The bias scales with how often the step keeps its value, which the dec-B954 record puts at no more than 0.2% from shape 2.5. I took that figure from the record and did not measure it.
- **The toys leave out the collapsed rescale move.** It marks every row on a random quarter of sweeps (chain.hpp, `if (rescaled) response_->markEveryRow()`). That dilutes the effect but does not remove it.

**probe-rule.R** (I ran it) is weak evidence:
- It shows the rows that stay in being stepped, but no row ever re-entered.
- |psi| ran into the hundreds, which is the rejection region.

My probe-marks2.R and probe-marks3.R cover what it misses: staying rows step, returning rows are drawn fresh, setWeights draws only the changed rows fresh, and some sweeps draw every row fresh.

## 3. Scope

**Shapes that reach it at default settings.** stepCostsLess turns negative between shapes 192 and 256 at small |psi|, and the step also needs |psi| below about log(100 b). So it is reached by:
- binomial fits with trials x weight of about 200 or more;
- logistic fits with count weights of about 200 or more;
- nbinom fits with y + r of about 200 or more (the route needs r fixed).

It is not reached by unit-weight logistic fits, by any fractional weight below about 200 (so not at weights 0.2 to 0.8), or by any shape below the crossover.

**Setters that reach it:**
- setActiveRows and setWeights: the pseudo-prior route and the toggle through weight 0.
- setPredictor: for example, imputing predictors given the latents; rows are marked only where the fit moves.
- Any every-row setter, when the call itself depends on the latents.

**Gates.** None can detect it:
- outer-step-exact.R calls setOffset every iteration, so every row is marked and drawn fresh every sweep. Its fractional arms sit below the crossover anyway. The stale arm tests something else.
- mask-redraw-exact.R integrates the latents out and runs probit.
- The embedding tinytest checks only the odds formula.

A detecting arm needs three things: a latent-reading outer step whose marked set depends on the latents, rows that take the step, and a raised stepKeep for power. referee4-engine-pseudo.R has that shape.

## 4. Sentences false as written (branch approximate-draws-s3)

**p3.tex:**
- **Line 205 (thm:sweep).** "chosen by anything except omega (marks, ...)": marks set by a contract-C outer step are not independent of omega.
- **Line 267 (thm:rule).** "the marks" is listed as an admissible input; this is false when they depend on omega_i.
- **Line 302 (thm:setters(a)).** "with fresh draws or the step at marked rows": false for fresh draws at marked rows. The proof's "whatever the marks choose" (line 313) is the failing step.
- **Line 330.** The pseudo-prior route as "a contract-C step", applied through (a).
- **Line 333.** "exact either way": false under contract C for whole shapes in the step region.
- **Line 342.** "commits the caller to contract C": implies such a caller is exact.

**p4.tex:**
- **Lines 198-200.** "both contracts are exact at changed rows and at rows that re-enter the fit".

**Plan (docs/plans/approximate-draws.md):**
- **Line 609.** "every setter is then exact with either a fresh draw or the step".
- **Line 670.** The help specification, first half.
- **Line 678.** "exact either way".
- **Line 689.** "reactivating a row is exact for a latent-reading sampler": the referees' toy stepped every in row and had no marks.
- **Line 772.** "exact for either kind of larger sampler".

**Help:**
- **man/dbartsSampler-class.Rd line 607.** The "given the latents" half.
- **Line 609.** The pseudo-prior route offered as exact, with its snippet.
- **Line 246.** "takes the route".
- **man/dbarts-embedding.Rd lines 61-62.** "Two kinds of outer step are both exact".
- **R/dbarts.R.** The same sentence in 10 method help strings: getLatents, setActiveRows, setData, setForestBasis, setModel, setOffset, setPredictor, setResponse, setState, setWeights.

## 5. What any fix must satisfy (not proposed)

1. For every row that can take the step, the choice between a fresh draw and the step must be independent of that row's latent, given the state the sweep starts from, under every outer step the help calls exact.
2. Under contract I, every row whose conditional changed must still be drawn fresh (cor:frac).

A rule based on marks alone cannot meet both at step-region shapes. The engine must know which kind of outer step it serves, or draw fresh at every row a latent-reading caller could mark, or the help must narrow the contract-C claim to callers whose marked set does not depend on the latents.

## Not checked, and calls I made

**Not checked:**
- An exact-posterior engine gate.
- The bias at default settings with the real step (its keep rate). The engine run used the test-only forced lazy step.
- Marks kept after a close call; this is rounding-level.
- nbinom with r estimated, the C API per-chain hook, and several chains.

**Calls I made:**
- I attributed the all-fresh sweeps in my probes to the collapsed rescale move by reading chain.hpp; I did not isolate it.
- I used the existing apx-s3 library and did not rebuild. I checked it only by timestamps and buildInfo()$mode; the alternative was a fresh build.
- I did not read scratch/apx-conv-ref/*.md.

No processes were left running.

Files are in scratch/apx-marks-ref/:
- referee4-own-pseudo-pg.R
- referee4-own-mh-accept.R
- referee4-engine-pseudo.R
- probe-marks.R
- probe-marks2.R
- probe-marks3.R
- progress.md
