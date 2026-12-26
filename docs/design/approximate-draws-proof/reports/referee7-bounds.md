# Referee: the bounds on the Polya-Gamma density (bounds.tex), the first of two

## Round 1, the theorems

**Verdict: SOUND AFTER FIXES.**

The analysis holds: the factorization, every bound on the remainder factor, the bounds on f, q and W, the left series and its start condition, the decision, the rounding lemma and the log-gamma. Every literature citation says what the note says it does. The fixes are to three of the stated limits, to the domain the note claims, and to how the bounds are computed in binary64. None of them makes the step inexact, because an undecided step keeps x. But in one psi range the note claims coverage the engine cannot reach, and two stated limits are wrong.

### Findings, ranked

**1. Medium-high: an unstated gap where the proposal is not finite (Section "Call 29's capped K", Lemma rates, Theorem round).** I ran this.
- In main's `tailPowerSum`, the tail sum v becomes subnormal from |psi| about 2.9e102 and zero from about 5.9e107. Above that, alpha = beta = +inf at K = 1, 16 and 1024, and `ruleK` returns -1 because D is NaN.
- So between 5.9e107 and 1.9e154 the capped proposal is not finite. The bounds on q become NaN, which the interval rules turn into the whole line, and a fractional row there never moves.
- The proposed run-time check passes silently, since inf > r_1.
- The note says the cap's domain is "psi with psi^2/2 finite", and Theorem round claims "every psi with sigma finite". Both are wrong.
- Evidence: `probes/betacheck2.py`, and `probes/prop.cpp` compiled against main's `pgdensity.hpp`, which gives beta = alpha = inf at 7e107 and finite values at 5e107.
- Fix, either of:
  - Take the mean draw b/(2|psi|) from |psi| >= 1e100. The note's own Chebyshev argument gives a relative sd of at most 1.6e-35 for b >= 2^-100, and a miss probability of about 3e-34 per draw.
  - Compute the tail sums scaled by sigma.

**2. Medium: the Fourier term overflows as computed, so a stated limit and a finiteness claim are wrong (Remark "Tightness"; Section "Rounding": W's upper bound "finite ... up to Omega").** I ran this.
- `pgbounds.py` computes x*2^-b*Lambda_n/(2b) one factor at a time. That product overflows, the exponential underflows to 0, and inf times 0 gives NaN, which becomes the whole line.
- So f's upper bound below shape 1, and with it W's upper bound (the accept certificate at a stuck point), is lost:
  - at every x for b at or below about 6e-103, not 7e-154 as stated;
  - for x above about Omega*b^3/(4 pi^2) at any b < 1: about 1e298 at b 1e-3, 1e301 at 0.01, 1e304 at 0.1, 1e307 at 0.5.
- Theorem q's term for b < 1 has the same flaw.
- Evidence: `probes/smallb.py`, and a direct `W_bounds` run.
- Fix: compute the term in log form, log x - b log 2 + log Lambda_n - log 2b + b phi_f - 3 pi^2 x/2. Take log Lambda_n as log(2 pi^2) + log n + log(n+1) + log1p(-3/(2n(n+1))), with log(n+1) <= log(2/b + 2). The bound is then finite at every b > 0, so the "7e-154" limit goes away.

**3. Medium-low: n = ceil(2/b) is computed as ceil(fl(2/b)), which can undercount (Theorem f(iv)).** I ran this.
- This happens at 111,495 doubles b in my scan. For example, b = fl(2/3) gives n = 3 with 3b < 2 by 1.1e-16.
- Then the step (1 + v^2/Lambda^2)^(-nb/2) <= (1 + v^2/Lambda^2)^(-1) in Lemma rho(e) fails. A shape of 2/3 is a natural weight.
- Fix: raise n until n*b >= 2 holds exactly (fma(n, b, -2) >= 0).
- Similarly, `logrho_q` tests (K-1)b + alpha >= 2 with a float sum and a 2^-40 margin. The summation error can reach about K*u, which is 2^-33 at K = 2^20. Use an interval sum, or drop the test with finding 4.

**4. Low-medium: a stated gap that is easy to close.** The keep below shape 1 where (K-1)b + alpha < 2 is correctly stated.
- It closes with a short lemma of my own (not refereed by anyone else). For finite J with total shape A, the Dirichlet integral gives p~(t) <= prod_j delta_j^a_j * t^(A-1) * e^(-delta_min t)/Gamma(A). This replaces the Fourier step in Lemma rho(e) for any A > 0.
- It also covers an unstated, remote sibling: a keep at a current point left of q's left edge, below shape 1, with A < 2.
- I checked it at 202 points at the engine's own proposals, with A as low as 0.0037: no failures, and the gap is about kappa*mu/x (`probes/dirichlet_q.out`). It held in all small-family checks too.

**5. Low: the stated reason for the beta > r_1 check is wrong.**
- Where v is normal, beta/r_1 is about 2 or more. Beta is a d^-2-weighted mean of the tail rates, about 2 sigma at large psi, not about d_{K+1}. So a 1e-13 relative error never threatens it (`probes/betamin.py`, K from 1 to 2^20).
- The check matters only where v is subnormal (2.9e102 to 5.9e107). There beta/r_1 - 1 falls to 4e-4, and was never <= 0 in 6e4 points (`probes/betasub.py`).
- The note's checks never exercised the engine's beta: `engine_proposal` computes alpha and beta in mpmath, not by `tailPowerSum`. So "the proposal's own doubles" holds only for the r_k. Validity is unaffected.

**6. Wording.** WPS Proposition 5 and Corollary 7 give only the shape of the terms and the existence of x*(h) for h >= 1, not an explicit start condition. "WPS states one for b >= 1 only" overstates it.

**7. Incidental, in main's code, outside the note.**
- `ruleK` returns -1 from |psi| about 1e6 to 1e9.
- Above about 1e9 it returns 2, because log1p(-1) gives D = -inf and the test passes.
- At 1e100 the guess casts +inf to int, which is undefined behavior; the plan already clamps it.
- So the note's "1e5 to 1e6, where only the cap exists" understates where the cap applies.

### What holds, and how I know

**Read and checked step by step:**
- Lemma factor, including the tilt's Laplace transform.
- Remark version.
- Lemma rho (a) to (e): Jensen and Bernoulli; the direct case for 1 <= b < 2; Chernoff; the chord on [0, theta], the bound on the twice-tilted density's characteristic function, and the integral pi*Lambda.
- Proposition f: M_f, the product pi/4, c_2 = (pi^2/3 - 3)/2, phi_f in closed form, and the plan's item 2b form at t = 3 pi^2.
- Theorem f (i) to (iv), Theorem q, Lemma qleft, Theorem W, Corollary floor.
- Theorem left: the term ratio and the start condition for every b > 0.
- Theorem decide and its thresholds against the S1 note's.
- The directed-rounding lemma, the library rule, Theorem lgamma, and the Chebyshev arithmetic at 1.9e154.
- Main's sum taking 0.5/|psi| past 1e154: confirmed in `ext_rng_simulatePolyaGamma`, which the note had only taken from the plan.

**Literature, read in the papers themselves:**
- Polson, Scott and Windle 2013: Definition 1, eq. (3), eq. (5), and the density series on p. 6.
- Windle, Polson and Scott 2014: Fact 3 item 2 (crediting Biane et al.), and Proposition 5's h >= 1.
- DLMF 5.11(ii), fetched: the remainder is bounded by the first omitted term and has its sign.

**Numerical probes I ran (mpmath at 50 to 60 digits, at most two processes):**

| Probe | What it covered | Result |
|---|---|---|
| My own references (`myref.py`) | Left series at adaptive precision, and a moment expansion at large x | Agree to 18 digits |
| `fbounds_probe.out` | Theorem f items 1, 2, 2b, 3: 21 shapes (1e-4 to 100, one-millionth either side of 1 and 2, and 2/3) by 17 x (0.005 to 1e6) | 645 checks; only 6 flags, all at exact equality (b = 1 or 2) within 1e-52 reference noise |
| `lemma_probe.out` | Lemma rho (a) to (e) on small exact families | 2,464 checks; only quadrature-noise equality cases, confirmed by `eqcases.py` |
| `round_probe.out` | The note's interval program for log f: b one ulp either side of 1 and 2, b up to 1e6, psi up to 1.8e154, x up to the largest double | 603 points, none outside |
| `q_probe.out` | Theorems q and W at the engine's proposals: psi up to 1e100, K from the rule, 1, 2 and 1024, x up to 1e300 | 1,248 checks, none outside |
| `rates_check.py` | Lemma rates (ii) | (C - r_1)/(uC) between 5.52 and 10.35 over 2e5 psi, so 14 holds |
| `leftstart.py` | Start condition for b from 1e-300 to 1e15 | Ratio <= 1 everywhere |

**The note's own scripts:** I reran `check_constants.py` and `check_lgamma.py`, and both outputs are byte-identical to the note's. I did not rerun `check_grid`, `check_rounding` or `check_decision`, which are heavy; my probes above cover new points instead.

## Round 9, the split and the left series from any term

**Verdict: SOUND AFTER FIXES.** Proposition "The split" holds by hand. So does Corollary "The left series from any term". Main's direct draw is exact and finite wherever the split sends the whole part. The measurement reproduces with my own code, and the cost table follows from `split.out`. One fix is substantive (finding 1). The rest are small. Option (e)'s statement of what it revises in dec-B636 matches the ledger's words, but it is incomplete (finding 4).

### Findings, ranked

**1. Medium: fix the fraction's rule past 1 + 2/phi.** I read the note and ran `probes10/frac.cpp` (`run1.out`, `run2.out`).
- The note (lines 1343-1346) rejects only the tries with U > e^-9.5. It sends every other try to the series from term m, which is about sqrt(phi y).
- At psi near 0 (the Levy form), Y = lam/Z^2. So E[m] = e^-9.5 sqrt(phi lam) E[1/|Z|], which is infinite in exact arithmetic. In binary64 it is finite but heavy-tailed. With the note's constant cap my runs at phi 0.99, psi 0 reached m = 199 and 93 in 4M draws.
- With Theorem fzero's own x-dependent bound, log g <= 3.65 + (phi + 1/2) log y - pi^2 y/2, m never exceeded 2 in the same runs. That bound falls below log 2^-53 near y = 9. The constant cap also disagrees with Proposition igreject, which uses Theorem f's upper end past 1 + 2/b.
- **Fix:** past 1 + 2/phi, use the x-dependent upper end. A try whose upper end is below U^+ is then never refined: it is a reject if that end is at most U^-, otherwise a counted close call. This covers U^- = 0, where k = 0. Each try's work is then bounded: the series runs only below about y = 9, at depth 4 or less.
- Practical effect today is small (about 3e-11 per try past a million terms), so this is a cost-bound fix, not an exactness fix.

**2. Low: Proposition split's M.** I read this. The proposition says M = (1+e^-|psi|)^phi <= 2^phi. Under the Levy form, M is (2cosh(|psi|/2))^phi, which is below 2^phi(1 + 2^-20). Fix: state both forms. "Below 2 tries" still holds.

**3. Low: Corollary anyterm's "the least m is about sqrt(bx)".** I read and checked this by hand. That is true at b <= 1, and whenever x is large against b. At large b and moderate x the least m is about 2x: at b = 100, x = 10 it is m = 15, not 32. Fix: restrict the phrase, or give the quadratic's root.

**4. Low: the decision should name all the rulings (e) touches.** I read the ledger myself (`ledger-search.mjs` for dec-B606, B636, B590 and B607).
- The quote "fractional rows take the step" is dec-B636's exact wording, and (e) changes it only below the crossover. Correct.
- dec-B590's "or not a whole number" carries the same routing. dec-B636 revised only dec-B590's criterion and restated the clause, so name dec-B590 too.
- dec-B607's ruled help passage says a changed fractional row carries a small bias when the larger sampler integrates the latents out. Under (e) that holds only for rows at and above the crossover outside region (I); under (c), outside region (I). The decision should say this help text narrows under (c), (d) and (e).
- Consequence, not required: `dbartsDrawLatents` could stop refusing fractional rows below the crossover.

**5. Low: option (c)'s "draws correlated from sweep to sweep" overstates the cost.** I read S1's step in `split.cpp` and `split.out`, and reran it. S1's step proposes independently of the current value, so the only correlation comes from keeps:
- 8 to 13% of steps just above shape 0.2;
- 2.5 to 5% at 0.5;
- at most 2% at 0.8 to 0.99;
- at most 0.2% from 2.5.

The difference between (c) and (e) is mainly cost. State it so.

**6. Low: plan F22 should say how the whole part is drawn.** I read `src/bartcore/model.hpp` lines 5144-5162. Main's `simulatePolyaGammaShape` draws `lround(b)` units. The split must pass n = floor(b), not b.

**7. Low: the decision's "Closed-form bounds decided every try".** Up to 5% of tries needed the series at depth 3 or more. Fix: "the left series' bounds decided every try, without main's slower evaluation".

**8. Note only.** The note says WPS Proposition 5 gives "an index past which the terms decrease, not an explicit one". WPS's n* is computable at run time: the first n where the ratio falls below 1. But it is valid only at h >= 1, because the factor 1 + (h-1)/(n+1) increases in n when h < 1. That is the corollary's real contribution. I read WPS lines 538-595.

### Checks that hold

**The split (proven by hand).**
- PSW eq. (6) gives the Laplace transform as prod(1 + t/d_k)^-b with d_k = 2(k-1/2)^2 pi^2 + c^2/2. Section 2.3 states closure under convolution ("This follows from the Laplace transform"). I read `psw.txt` lines 227-307.
- floor(b) is exact. b - n is exact by Sterbenz, since n <= b < n+1 <= 2n when n >= 1; at n = 0, phi = b.
- The kernel is alpha pi~ + (1-alpha) delta_omega, with alpha and pi~ free of omega. So pi~ is stationary, and Doeblin gives uniqueness.
- Convolving with PG(n) does not increase total variation, so the distance from PG(b, psi) is at most 2Mc/(1-Mc).
- This is consistent with dec-B606's words: "a close call keeps the row's old value and is counted per fit; ... a fit with a nonzero count warns".

**Corollary anyterm.**
- The two rational factors multiply to exactly 1 + b(2n+1+b)/((n+1)(2n+b)), and log(1+R) <= R gives the stated ratio bound at every b > 0, b < 1 included. I checked this by hand and on a grid (`probes10/ratio.py`; the smallest margin is >= 0).
- The threshold increases in n, the terms tend to 0, and the remainder argument from N >= m-1 holds.

**Main's direct draw** (I read `src/external/random.c` lines 557-690).
- It is PSW's method with t = 0.64, a truncated inverse Gaussian and an exponential tail. It is exact in exact arithmetic, and the squeeze ends even when the coefficients underflow.
- It returns the mean, 0.5/|psi|, past |psi| = 1e154. The split sends it |psi| below about log(100 b), so below about 11.5 at shapes under the crossover, which is far inside its range.

**My rerun** (`probes10/frac.cpp`, own rejection code, S1's step copied from the author's `split.cpp`, main's random sources compiled into `probes10/obj`; one core, each call under `timeout`).

| Check | My result | Author's result |
|---|---|---|
| Tries a draw | match M at every cell (e.g. 1.4139 against 1.4142; 1.9849 against 1.9862) | match M |
| Close calls | 0 in about 90M tries (bracket widened by 8u, not certified) | 0 in about 4.9M tries |
| Means and variances | within sampling error; worst single seed z = -3.19 at phi 0.99, psi 3; pooled over 8 seeds z = -1.52 | largest \|z\| 2.5 |
| Time, phi 0.5 and 0.99 near log-odds 0 | 0.054 to 0.115 us a draw | 0.07 to 0.15 us |
| Step at shape 2.5 | 61 to 70 us | 61 to 69 us |
| Main's PG(1) | 166 to 205 ns | 167 to 199 ns |

The cost table recomputes from `split.out` (n times the PG(1) cost, plus the fraction's draw), as do the 150, 30, 2.5 and about 1,000 times ratios and "about 1 s against 1 ms". One artifact in my own runs: the 0.967 variance ratio at psi 1e-7 comes from cancellation in my probe's reference formula, not from the draws.

### NEW premises

| Premise | Status | How checked |
|---|---|---|
| PG(n) + PG(phi) = PG(n + phi) | Holds | Read PSW eq. (6) and Sec. 2.3 |
| Split exact; keep under dec-B606; stationary within 2Mc/(1-Mc) | Holds; add the Levy form's M (finding 2) | Proven by hand |
| Left series bracketed from any term | Holds; "about sqrt(bx)" only at b <= 1 or x large (finding 3) | Proven by hand; `ratio.py` |
| Fraction's draw: tries, time, depth, 0 close calls | Holds; "closed-form" wording (finding 7); the depth bound needs finding 1 | Ran `frac.cpp` |
| Main's PG(1): 167-199 ns, Devroye's method, exact, mean past 1e154 | Holds | Read `random.c`; ran |
| Main's step: 42-121 us, 2.35 ms at 0.05 | Holds at 0.5 and 2.5; other shapes taken from `split.out` | Ran |
| Cost table, split against (c) | Holds | Computed from `split.out` |
| 10,000 rows of 0.5: 1 s against 1 ms | Holds | Computed |
| (e): about 470 lines and 8.5 hours | Estimate; plausible | Not checkable |
| (e) "revises dec-B636's 'fractional rows take the step' below the crossover" | Right by the words; also name dec-B590 and dec-B607 (finding 4) | Read the ledger |

Each option stands alone; (e)'s region (I) clause leaves out "shape 0.2 or less", which is equivalent because n = 0 there.

Every figure above I read or ran. Probes and runs are in `probes10/` (`frac.cpp`, `ratio.py`, `run1.out`, `run2.out`, `run3.out`, `plan-1a432beaa.md`).

## Round 10, the rule for a try

**Recheck 10 verdict: SOUND.** The tenth round fixes the tail defect. Nothing in it needs changing; two optional notes follow.

### 1. The fraction's try rule and the new bound

**The E bound, by hand.** Theorem f(iv) takes n = ceil(2/phi). At phi <= 1, n <= 2/phi + 1 <= 3/phi. So n(n+1) <= 9/phi^2 + 3/phi <= 12/phi^2, which gives Lambda_n <= 24 pi^2/phi^2. With 2^-phi <= 1 and e^(phi phi_f) <= e^(phi_f):

E <= 12 pi^2 e^(phi_f) y phi^-3 e^(-3 pi^2 y/2).

The factor y e^(-3 pi^2 y/2) decreases past y = 2/(3 pi^2), so its largest value on y >= 9 is at y = 9. The other term bounds from Theorem fzero's proof used only x >= 3, so they hold on 9 <= y < 1 + 2/phi as well.

**The same bound in mpmath at 50 digits** (`probes11/ebound.py` -> `ebound.out`):
- The constant is 12 pi^2 e^(phi_f) 9 e^(-27 pi^2/2) = 1.29699e-54, so 1.3e-54 holds.
- The exact E, with Lambda_n at n = ceil(2/phi), is at most 6.5% of 1.3e-54 phi^-3 over a grid of phi from 1e-20 to 0.89 and y in [9, 1 + 2/phi).
- E <= 1 exactly when phi >= (1.3e-54)^(1/3) = 1.0914e-18, so the cutoff 1.1e-18 holds.

**A close call at y >= 9 needs U below 2^-53, when phi >= 1.1e-18.**
- At phi >= 0.25, y >= 9 lies past 1 + 2/phi, where E < 2e-16. The bound at y = 9 is 3.65 + 1.5 log 9 - 4.5 pi^2 = -37.47, below log 2^-53 = -36.74.
- At phi < 0.25, the log term is at most 0.75 log 9. With E <= 1 the bound is at most -38.1.
- Theorem f(iv)'s exact upper end at y = 9 is -38.35 at phi = 1 and about -41.7 at small phi. It decreases in y on [9, 29] at every phi I tried, and stays below 2^-53 down to phi = 6.98e-20. So the stated cutoff is conservative.
- At y >= 9 the upper end of g is below 2^-53, and U^+ is at least 2^-53, so no try there can be accepted. A close call needs U^- = 0, that is k = 0.
- Below the cutoff, the chance of a proposal past 9 is below phi/7.5 under the Levy form: P(|Z| < phi/6) <= phi/(3 sqrt(2 pi)) = phi/7.52. Under the inverse Gaussian the same holds up to a factor e^(phi^2/72), which is 1 for practical purposes.

### 2. Bounded work, and the probe

**Each try's work is bounded.** Step (1) forms only closed forms. Step (2) forms at most 64 terms, and only below y = 9. Anything left after that is a close call. In practice the 64-term limit never binds (`probes11/terms.py` -> `terms.out`):
- Below y = 9, the least valid m is at most 2.
- The terms fall under 2^-53 times the running sum of magnitudes by n = 26 at worst (phi 0.79, y 8.63). This matches the note's "about n = 26".
- The author's run never formed more than 12 terms in a try.

**`split10.cpp` follows the rule, with two substitutions.** I read its diff against `split.cpp` and its output.
- **The upper end.** It uses Theorem fzero's form plus 1.3e-54 phi^-3 in place of Theorem f(iv) itself. That form is never below f(iv), so it rejects no more tries than f(iv) would. The zero close calls therefore carry over to the real rule.
- **The lower end.** There is none. That changes nothing at y >= 9, since no accept is possible there. What it leaves unshown is the Theorem f(iii) lower-end path at 1 + 2/phi <= y < 9, which arises only when phi > 0.25. The probe sends those tries to the series instead, which Corollary anyterm makes valid. So the cost and decisions of step (1)'s lower end there are not measured.
- **Cells not run.** All cells have phi >= 0.05, so phi below the 1.1e-18 cutoff is covered by the proof only.

### 3. The small statements

- **M under the Levy form.** The Levy form is used only where fl(phi |psi|) < 2^-20, which implies phi |psi| < 2^-20 because rounding is monotone. Since log cosh z <= |z|, (2 cosh(|psi|/2))^phi <= 2^phi e^(phi |psi|/2) < 2^phi e^(2^-21). That holds. "Below about 2" is the right wording: M can exceed 2 by a hair when phi is within about 7e-7 of 1.
- **Corollary anyterm's least m.** The root of 2m^2 + (b+2)m + b - 2bx = 0 gives the stated formula. It agrees with a direct search at all 90 points (b from 1e-6 to 1e6, x from 0.01 to 1e8). The "about sqrt(bx)" and "about 2x" readings hold.
- **The plan** (`probes11/plan-b5440549b.md`, lines 2696-2711) carries floor(b), the 64 terms, 1.3e-54 and 1.1e-18.

**Optional notes, not fixes.**
- Since no accept is possible at y >= 9 when phi >= 1.1e-18, Theorem f(iii)'s lower end is needed only at 1 + 2/phi <= y < 9. The rule could say so.
- The phi/7.5 tail statement also holds under the inverse Gaussian, up to the factor e^(phi^2/72).

I ran everything above myself, each run under `timeout` on one core, and did not read the second referee's files.  Probe files are in `probes11/`.

My recheck 9 report (SOUND AFTER FIXES, findings 1 to 7) stands as sent; the tenth round's response says it takes its findings 1 to 3 and 8. I checked findings 1 to 3 here and did not recheck the decision and plan fixes for findings 4 to 7.
