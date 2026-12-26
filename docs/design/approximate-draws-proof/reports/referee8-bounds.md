# Referee: the bounds on the Polya-Gamma density (bounds.tex), the second of two

## Rounds 1 and 2, the theorems and their repairs

**Verdict: SOUND AFTER FIXES.** The analytic bounds, the decision through endpoints, the outward rounding, the certified log-gamma and Lemma rates all hold, and I constructed no point where a decision through the bounds differs from the exact step. The fixes below are about the note's stated domain, two claims about how bounds are evaluated, and wording. None of them changes the mathematics of a theorem.

### Findings, ranked (each says whether I ran it or read it)

1. **Medium. Section 9 (lines 520-521): the claim "the cap's domain is finite b>0 and psi with psi^2/2 finite" is false for the engine's proposal.**
   - From |psi| about 5.87e107, `tailPowerSum`'s second tail sum v underflows to 0, at K = 1024 and at K = 1. It is already subnormal from about 1e103.
   - So alpha and beta become +inf. `ext_rng_simulateGamma` returns NaN for an infinite shape, the draw y is NaN, and every step is a close call before any decision. A fractional row is stuck for |psi| from 5.87e107 to 1.9e154, inside the claimed domain.
   - The note's bounds turn NaN there (the whole line), which is safe but decides nothing.
   - Fix, either:
     - extend the "row takes b/(2|psi|)" rule down to a threshold where alpha and beta stay finite, for example |psi| > 1e100. There the relative SD sqrt(2/(b|psi|)) is below 1.6e-35 for b >= 2^-100, so the same rounding argument applies; or
     - rescale the tail sums (carry sigma^{3/2} v) so they do not underflow.

     Either way, state the threshold in the note.
   - Ran: `capedge.py`, a Python binary64 replica of `targetRate`, `tailPowerSum` and `Proposal::build`, not the compiled engine.

2. **Low-medium. The remark after Theorem decide (lines 402-404) and the paragraph after Theorem round (lines 447-449) say W's upper bound stays finite up to the largest double. That depends on how the bound is evaluated, and as the author's `pgbounds.py` evaluates it, it is false below shape 1.**
   - The (iv) term x*2^-b*Lambda_n/(2b)*exp(...) is computed as a product, so it overflows to inf, then inf*0 gives NaN and the upper end is +inf.
   - Measured: the upper end is +inf from about x = 1e306 at b = 0.5, by x = 1e300 at b = 1e-3, and at every x for b = 1e-150. In that program the shape limit is about 6e-103 (from Lambda_n/(2b)), not the stated 7e-154.
   - Fix: evaluate the term in logs, log x - b log 2 + log Lambda_n - log 2b + bphi_f - 1.5pi^2x, then exp. Lambda_n about 8pi^2/b^2 then enters only through its log, which also removes the stated 7e-154 limit: that limit is an artifact of the evaluation, not of the method.
   - Ran: `probe_round.py`.

3. **Low. Theorem f(iv) (line 196): n = ceil(2/b) computed in binary64 can break the hypothesis Sum_{J'} a_j >= 2 of Lemma rho(e).**
   - For b = fl(2/3), fl(2/b) is exactly 3, so n*b = 3*fl(2/3) < 2 by one ulp. This happens for about 45% of b = fl(2/m) with m < 2e5. `pgbounds.py` does exactly this.
   - The bound remains true with a huge margin, but the evaluated program falls outside the proven statement.
   - Fix: increment n until n*b >= 2 holds exactly (for example via fma), or use n + 1.
   - Ran: a short Python check.

4. **Low. Lines 239-242: the reason given for the run-time check beta > r_1 is wrong.**
   - In the engine's doubles, (beta - r_1)/beta is never below 0.12 over K from 1 to 2^20 and |psi| from 0 to 1e120 wherever beta is finite. beta about max(2sigma, about 3aK^2), so the relative gap is of order 1 and never near the tail sums' 1e-13 error.
   - The check is an exact comparison of doubles, so it is harmless and can stay as a guard. But the guard that actually matters is "alpha and beta finite" (finding 1): with beta = +inf the check passes.
   - "None failed in the checks" refers to the author's `engine_proposal`, which uses exact moments, not `tailPowerSum`.
   - Ran: `capedge.py`.

5. **Low, wording. (A2w) at lines 76-79 is not "the part of (A2s)".** The S1 note's (A2s) speaks only of normal results; (A2w)'s subnormal clause is a new assumption. It should also name zero (underflowed) results, and S2's math-library test should check exp at subnormal results.
   - Read: `s1-evaluator.tex` lines 44-46 and `pgdensity.hpp` lines 46-50.
   - The library rule w+- itself is correct under (A2w); I checked it by hand.

6. **Low.**
   - **Lemma rates (line 227)** assumes (A1) but not the S1 note's contraction rule (A3). Under GCC's default fused multiply-add, (0.5psi)psi + c^_1 can become one rounding. The bound still holds: over 2e5 values of psi, fused and unfused, (C - r_1)/(uC) stays between 5.73 and 10.48, under the proven 14 (ran `rates.py`). Add a sentence.
   - **Theorem decide (lines 377-379):** the differences l_f^- - l_q^+ that form W's enclosures need outward rounding too. The parenthetical reads as if only the enclosure ends are rounded; `pgbounds.py` does round the differences.

7. **Low, completeness of the "where" lists.**
   - A keep at a current point left of q's left edge (about 1e-152), below shape 1 with (K-1)b + alpha < 2, has no upper bound on q, so it is a counted close call. The note says "certified the same way" (lines 499-500). Accepts are fine there through Lemma qleft.
   - A proposed y of 0 or non-finite (underflow) is a close call in main's `decideStep`, although f(0) = 0 makes the exact step keep.
   - Both are vanishingly rare; list them with the stated limits.

8. **Info. The |psi| > 1.9e154 rule.** b/(2|psi|) is subnormal or 0 for small b at large |psi|; for example b = 2^-100 at |psi| = 1e308 gives 0, a point outside PG's support. Check that the step that uses omega tolerates this. Main's PG(1, psi) returns 0.5/|psi| past 1e154; I read that at `ext_rng_simulatePolyaGamma`.

### Each stated limit, checked

| Limit as the note states it | Stated correctly? | Only gap? |
|---|---|---|
| beta > r_1 needs a run-time check | Correct as a guard | Rationale wrong (finding 4); the real gap is infinite alpha, beta (finding 1) |
| Shapes below about 7e-154 | Not a real limit of the method | Artifact of evaluation (findings 2, 3) |
| Keep below shape 1 where (K-1)b + alpha < 2, past q's right edge | Yes | Plus the mirror case left of q's left edge (finding 7) |
| The row past \|psi\| about 1.9e154 | Yes, but in practice the capped proposal already fails from 5.87e107 | Finding 1 |
| Main's sum past 1e154, taken from the plan | Yes | I read `ext_rng_simulatePolyaGamma`: the PG(1, psi) draw returns 0.5/\|psi\| there |

### What holds, and how I know

All the probe scripts named below are in the working directory.

- **Read and checked by hand:**
  - Lemmas factor and rho (a) to (e): the chord, the twice-tilted Fourier bound Lambda/2, and Lambda_n.
  - Proposition f's constants: c_2, phi_f = 2.18852 and M_f.
  - Theorems f, q and W, the left series theorem, Lemma qleft and Corollary floor.
  - The Remark on which density version the evaluator encloses.
  - Lemma rates (i) and (ii).
  - Lemma dirround, including overflow.
  - Theorem decide: soundness, the strict order of the two thresholds, and no inf - inf.
  - Theorem lgamma's recurrence and its 2^1014 branch.
  - Section 9's relative SD (1.15e-62) and Chebyshev bound (1.8e-88).
- **Literature:** I read Fact 3.2 of the 2014 Windle, Polson and Scott paper in the PDF and confirmed the a_n series and the ratio. I fetched DLMF 5.11(ii): for real positive z, the remainder after k = n-1 is bounded by the first neglected term and has its sign.
- **Ran, with my own references** (in `refb.py`: the alternating series at precision matched to the cancellation, a moment expansion at large x, and Moschopoulos' series for q, cross-validated to 1e-58):
  - `probe_f.py`: 334 points, 0 violations, at b from 1e-3 to 100 including 1 +- 1e-6 and 2 +- 1e-6, x = mu(1 + 1e-6), the Chernoff start, and x_L(1 - 1e-6).
  - `probe_q.py`: 1,144 points, 0 violations, on the engine's doubles at the rule's K, K = 1 and K = 2, |psi| in {0, 8, 50}. Theorem W's algebra holds exactly.
- **Ran, on the author's `pgbounds.py`:**
  - `probe_round.py`: certified log-gamma at 19 adversarial doubles (around 10, 1 - 2^-53, 2^-1074, 2^1014 and the largest double), 0 misses.
  - `probe_decide.py`: 6 new cells x 40 steps, plus about 330 uniforms placed on or next to the true r: 0 wrong decisions. Every uniform whose interval held r ended as a close call.
- **Ran the author's `edges` binary read-only** at b = 1 and |psi| = 1e6, 1e8 and 1e10: f is decided out to x >= 5e3, well past mu = b/(2pi^2). So the factorization's x > mu requirement leaves no gap at large psi. q at the capped K is not measured anywhere, because that binary cannot build a capped proposal.
- **Not rerun:** the author's own `check_*.py` scripts. I used independent references instead.

### Open

- **Recommendation:** fix finding 1, and say in the note where the capped proposal ends, before S2 builds call 29. The alternative is to accept stuck rows at |psi| >= 5.87e107 as a stated limit.
### Fix round (2026-12-15)

**Verdict: SOUND AFTER FIXES.** All eight of my findings are fixed or rightly stated as limits, and the new
material (Lemma "A finite sum of gammas", its corollary, Theorem q, Propositions "Draws of 0 and +inf" and "The
mean draw", the log form) is correct. Four small fixes remain; none changes a theorem. Every run below had a
`timeout`; scripts are in this directory, the C++ probes are the author's binaries in
`probes/`, run read-only.

#### My first-round findings

| # | Status | How I checked |
|---|---|---|
| B1 cap domain | Fixed: guard on finite sigma, alpha, beta; mean draw from fl(b\|psi\|) >= 2^222; band stated | Proposition "The mean draw" re-derived by hand (cumulants, Var/m^2 <= 2 coth(A)/(b\|psi\|), Chebyshev 2^-101 < 2^-99, correct rounding of (0.5b)/\|psi\|, the 2^-1074 floor a neighbor of 0): holds. Edge probes rerun (below) |
| B2 W upper not finite below shape 1 | Fixed (log form) | Read `logrho_f_upper_small`, `log_sum_exp_hi`; ran `probe_fix.py`: 90 points, b from 5e-324 to 0.999, x to the largest double: all finite, none below the exact bound with exact n |
| B3 n b < 2 | Fixed: n exact in the theorem, the program uses Lambda^+ = 2 pi^2 (2/b+1)(2/b+2) >= Lambda_n; the 8/3 cost checked by hand | read |
| B4 guard rationale | Fixed | read |
| B5 (A2w) | Fixed: clauses (ii), (iii) named as new, the library test extended | read |
| B6 contraction, rounded differences | Fixed | read |
| B7 keep left of q's edge; y = 0 or inf | Fixed (Lemma dir; Proposition "Draws of 0 and +inf") | proof checked by hand; see finding 3 |
| B8 b/(2\|psi\|) underflow | Fixed (floor at 2^-1074) | read |

#### New material, the author's list

1. **Lemma "A finite sum of gammas"** (proved again independently): the induction holds, since
   lambda' s + lambda_n (t - s) lies between lambda_min t and lambda_max t and the Beta integral closes it.
   Ran: 150 random sums of 2 to 4 gammas (shapes 1e-3 to 6, rates 0.1 to 100) against Moschopoulos' series at
   60 digits, 0 outside. The corollary's S(t0) cases and Theorem q's E_q follow; the program's
   `log_sup_tpow_exp` (convex h, h(0) = 0; d a lower bound on delta_min only enlarges the sup) and `lgamma_lo` are
   valid. Ran: q's two-sided bounds below shape 1 at remainder shape < 2 (b 0.3, 0.05, 1e-3; x from 5e-324 to 5),
   54 points against Moschopoulos, 0 outside.
2. **Proposition "Draws of 0 and +inf"**: (a) holds. The Y-dependence of the bound is
   -(A + 1/2) log Y - b^2/(8Y), increasing for Y < b^2/(8(A + 1/2)), and the stated condition is stronger.
   (b) holds for the Jensen and Chernoff lower bounds on log rho_q (finding 3).
3. **Proposition "The mean draw"**: correct (above). The call not to rescale the tail sums rests on the measured
   edge. I reran `encscan` at every level (fac 1) where the note puts the edge: b 1 decides at 5e16 and not at
   7e16 or 1e17; b 2.5 at 1e16, not 3e16; b 1e3 at 1e13, not 1e14; b 1e5 at 1e11, not 1e12; b 0.5 at 1e17, not
   1e18; b 0.01 and 1e-3 at 1e18, not 3e18 and 1e19. The `stepscan` table runs whole steps over all levels. So
   the table and the call hold: rows with b above about 1e-85 meet the edge long before the tail sums fail.
   But see finding 1 on how `onset.out` and `onset2.out` were made.
4. **Log form** against `logrho_f_upper_small` and `logrho_q_upper_small`: it matches the note. Log Lambda^+,
   log(kappa mu/x), the max-shifted sum and the Fourier form gated on A_J's lower end are all correct; one nit is
   finding 2.
5. **Stated limits, the band (call F1)**: the statement is right. At b\|psi\| = 1e16 the relative SD is
   sqrt(2e-16) = 1.4e-8; a sub-gamma tail needs b\|psi\| near 2^128; 2^222 = 6.7e66; b < 3.5e-88 past 1.9e154.
   **Plausibility**: in a fit, no. A fractional row reaches the band only with \|psi\| >= 1e11 (b 1e5) to 1e17
   (b near 1). psi is the linear predictor (less log r): the trees' leaf values have Gaussian full conditionals
   and stay near the data's scale, and the response probability already saturates to 0 or 1 in binary64 past
   \|eta\| of about 37 to 745. Only an offset set by the user or by a larger sampler through setOffset can put a
   row there. I agree with F1's (a), counted and warned.

#### Findings, ranked

1. **Low-medium. Section 9's "very small shapes" limit (Stated limits, item 2) is mismeasured and understated.**
   - `encscan0.cpp`, which made `onset.out` and `onset2.out`, loops `for (int l = 0; l < 1; ++l)`: level 0 only,
     although its header says every level. Level 0 marks points undecided that level 2 decides. Ran: b 1e-5 at
     \|psi\| 1, undecided at levels 0 and 1, decided at level 2 (log f 5.1841 +- 2.6e-12); `onset2.out` lists it
     as undecided.
   - Rerun at all levels, the small-shape edge also reaches ordinary psi, which the note does not say. Ran at
     \|psi\| 1, x = b/2 (about twice the mean): f undecided at every level for b 1e-6, 1e-7, 1e-8, 1e-9 and
     1e-10 (and at \|psi\| 2 for b 1e-10), while b 1e-6 decides at \|psi\| 4, 8 and 50, and b 1e-4 and 1e-3
     decide.
   - The note's example says only "at b 1e-10 none at \|psi\| 1e10".
   - Effect: such rows now get certified keeps from draws of 0 (the step probe at b 1e-6, \|psi\| 1 and 0.5:
     every draw underflowed). Their accepts are close calls.
   - Fix: regenerate the onset tables with all levels (or `encscan`), and state limit 2 as measured: at
     b <= 1e-6 near \|psi\| 1, f is not decided near its mean. The plan's fix-round item 3 repeats the 1e10
     example and needs the same correction.
2. **Low. `logrho_q_upper_small` sets t0 = 0.5 * x, commented "exact unless x is the smallest subnormal".**
   - That is false: any subnormal x with an odd last bit rounds to even, possibly upward, which shrinks the set
     over which the sup is taken.
   - Ran (`probe_half.py`, x = 3, 5, 7, 9 times 2^-1074): no failure, since the kappa mu/x term leaves a slack of
     700 or more in log there.
   - Fix: use nd(0.5x) in the program, and in S2, to match the proof.
3. **Low, wording. Proposition "Draws of 0 and +inf"(b) says "rho_q^- any lower bound of Theorem q".**
   - Theorem q now includes Lemma dir's lower bound on log q. Put in rho_q form, that bound is
     const + (A - b) log x - (lambda_max - r_1) x, which is not increasing in x, so its value at Omega does not
     bound Y >= Omega.
   - The proof's monotone claim holds for the Jensen and Chernoff forms only. Restrict the statement to those
     forms.
4. **Low. Stated limits should list Proposition "Draws of 0 and +inf"(a)'s condition.** Where
   2^-1000 > b^2/(8(max(A,1) + 1/2)), that is b below about 1e-150 (higher where alpha is large), a draw of 0
   stays a counted close call.

**Not rerun:** `check_fixes.py`. I checked its claims independently instead (`probe_fix.py`, `probe_half.py`,
the encscan reruns).

## Round 9, the split and the left series from any term

**Verdict: SOUND AFTER FIXES.** I proved Proposition "The split" and Corollary "The left series from any term" by hand, and both hold. Main's direct draw is exact and finite wherever the split uses it, and the measurements hold up when I rerun them with my own seeds. One design statement needs correcting: far out in the tail, the left series cannot decide a try at a practical cost, so the fraction's tries need closed-form bounds there.

### Findings, ranked

**1. Far in the tail the fraction's tries must use Theorem f's closed forms, not the left series (medium-low; the note, after the split proposition, and the probe).**
- The note says: past 1 + 2/phi, Theorem fzero's bound log g <= -9.5 rejects every try with U > e^-9.5, and "everywhere else the left series decides".
- For a try past 1 + 2/phi with U <= e^-9.5, that means summing from a term m of about sqrt(phi x), then roughly 9 sqrt(x) terms until they decay. The Levy proposal has no upper limit, so this cost has no bound.
- I ran a copy of `split.cpp` with an added "tail" mode (`round9/tail.out`), at phi 0.5 and U = 1e-5:

  | Proposal value y | Terms | Outcome |
  |---|---|---|
  | 1e4 | 544 | decided |
  | 1e8 | 58,520 | decided |
  | 1e12 | 2,000,000 (the probe's term limit) | close call |
  | 1e14 | 2,000,000 (the probe's term limit) | close call |

  The 2-million-term limit is a setting in `split.cpp`; the method itself states none.
- Such tries are rare. At phi 0.5, Y > 1e12 together with U < e^-9.5 happens about 1.5e-11 per try. But without a limit a single try could run for hours or never end.
- The fix is already in the note's own text after the rejection proposition: past 1 + 2/b it uses Theorem f at log-odds 0 for the upper end and f(iii) for the lower end, valid at b <= 1, both closed form. Make the fraction use these past 1 + 2/phi, use Corollary anyterm only up to a stated term limit, and count a try past that limit as a close call.
- "No call to main's slower evaluation" still holds with this fix.
- The decision's "closed-form bounds decided every try" should read "the series and closed-form bounds". The probe's series bracket was widened by 8u, not the certified rounding.

**2. Credit (low; the note).**
- Windle, Polson and Scott (2014), Section 6 (read), already split a shape into pieces: they draw J*(n, z) for n > 4 as a sum of J*(b_i, z) with b_i in (1, 4). Polson, Scott and Windle sum PG(1) draws.
- So splitting a shape is published practice. What is ours is drawing a fraction below 1 by inverse-Gaussian rejection, and the proof behind it.
- The decision has also dropped the 2014 Figure 1 credit that round 8 added; restore it.

**3. Small slips (low).**
- **Proposition split's bound M <= 2^phi.** Under the Levy form M = (2cosh(|psi|/2))^phi, which exceeds 2^phi by at most a factor e^{2^-21}. Write M <= 2^phi e^{2^-21}, or say "below about 2".
- **The decision's "(c) ... 30 to 1,000 times below shape 10".** The 30 is at shape 10.5. Say "150 to 1,000 times below shape 10", or "30 to 1,000 up to 10.5".
- **The dec-B914 paragraph still says "nothing carries over from the last sweep".** Under the kept-value rule a close call does carry the old value over. Write "nothing carries over except after a rare, counted close call".

### 1. The proofs, by hand
- **Convolution.** Read Polson, Scott and Windle (2013), eq. (6) and the last paragraph of Section 2.3. The Laplace transform is the product over k of (1 + t/d_k)^-b with d_k = 2(k - 1/2)^2 pi^2 + c^2/2, and the paper states that the class is closed under convolution at equal tilt. The note's d_k matches.
- **Forming the fraction exactly.** n <= b < n + 1 <= 2n when n >= 1, so b - n is exact by Sterbenz's lemma.
- **The kernel under dec-B606's keep.** A sweep returns W + F', where W is main's sum and F' the accepted try, or keeps omega on a close call, with probability 1 - alpha.
  - alpha depends on (phi, psi) only.
  - So pi~ = PG(n, psi) convolved with the accepted-try distribution p~ is stationary, and it is unique by Doeblin.
  - Convolution does not increase total variation, so pi~ is within 2Mc/(1 - Mc) of PG(b, psi), from the rejection proposition's bound.
- **Corollary "The left series from any term".**
  - The two rational factors of a_{n+1}/a_n multiply to exactly 1 + b(2n+1+b)/((n+1)(2n+b)). I checked this by expanding: the numerator minus the denominator is b(2n + b + 1).
  - So log(1 + z) <= z gives the stated bound for every b > 0 and n >= 0.
  - The threshold increases with n, the terms tend to 0, and the remainder from a_{N+1}, where N + 1 >= m, is a decreasing alternating series.
  - Numerical check (`round9/anyterm_b.py`, ran, 60 digits): 8,211 cases with b from 1e-12 to 1e8 and n from 0 to 1e12. Every case holds; the smallest relative margin is +5e-25.
- **Ledger.** I searched dec-B606 and dec-B636.

### 2. Main's direct draw (read, `src/external/random.c` lines 557-680)
- It is Devroye's alternating-series method as Polson, Scott and Windle describe it: an inverse Gaussian truncated to (0, 0.64], an exponential piece past it, and squeezes on partial sums.
- It is exact under perfect arithmetic. That is the package's standard, which dec-B606's text applies to the sum.
- Under the split the whole part sees |psi| < log(100b) < 40.7, so z < 20.4.
- Everything stays finite there: the tail probability, the truncated inverse Gaussian at z < 1/t, and z = 0.
- It returns 0.5/|psi| only past 1e154. As the author says.

### 3. Measurement
My copy of `split.cpp` (`round9/split_b`) has the tail mode added. I compiled main's random sources myself and used seeds 11 and 12, one core, each call under a time limit.

| Case | My result | Exact or author's |
|---|---|---|
| Fraction 0.5, log-odds 0: tries per draw | 1.4152 and 1.4164 | 1.4142 |
| Fraction 0.99, log-odds 0: tries per draw | 1.9887 and 1.9885 | 1.9862 |
| Log-odds 0.5: tries per draw | 1.2688/1.2679 and 1.6011/1.5973 | 1.2675 and 1.5989 |
| Moments, all cells | within sampling error, \|z\| <= 1.03 | |
| Close calls | 0 in about 4.8M tries | |
| Fraction draw time | 0.11 to 0.17 us | 0.10 to 0.15 (machine loaded) |
| Step at shape 2.5 | 65.8 us (log-odds 0), 64.8 (log-odds 1) | 61 to 69 |
| Main's PG(1) | 166.6 ns | 167 |

- The author's tries were all slightly below exact with one shared seed. Mine lie above, so that was seed noise.
- **The cost table follows from what ran:** 2 x 0.167 + 0.104 = 0.44 at shape 2.5; 10 x 0.167 + 0.10 = 1.8 at 10.5; 100 x 0.167 + 0.10 = 16.8 at 100.5. The ratios 990, 157, 30 and 2.5 match.

### 4. Decision options and dec-B636
- Each of options (a) to (e) is written out in full and stands alone.
- In (e), shapes of 0.2 or less are not named, but the split with a whole part of 0 is the same full-shape draw, so nothing is missing.
- **(e)'s revision of dec-B636 is stated correctly.** The ledger's rule ends "fractional rows take the step". (e) changes exactly that below the crossover. Above it, fractional rows still take the step "as whole rows do", and whole rows are unchanged.

### NEW premises
| Premise | Verdict | Evidence |
|---|---|---|
| PG(n, psi) + independent PG(phi, psi) = PG(n + phi, psi) | holds | PSW 2013 eq. (6), Sec. 2.3 (read) |
| Split exact; close calls keep; stationary within 2Mc/(1-Mc) | holds | by hand |
| Left series bracketed from any term at every x | holds in exact arithmetic; far out in the tail it needs about sqrt(x) terms, so the closed-form bounds must decide there (finding 1) | by hand; `anyterm_b.py`, `tail.out` (ran) |
| Fraction 1.00 to 1.98 tries, 0.06 to 0.15 us, 95-100% decided by two terms, 0 close calls | holds; "closed-form" should read "series and closed-form" | `run1.out` (ran) |
| Main's PG(1) 167 to 199 ns; Devroye's method; exact; 0.5/\|psi\| past 1e154 | holds | `random.c` (read); 166.6 ns (ran) |
| Step 42 to 121 us, 2.35 ms at 0.05 | holds | 64.8 to 65.8 us at 2.5 (ran); rest read |
| Cost table, split against (c) | holds | arithmetic checked |
| 10,000 rows of weight 0.5: about 1 s against 1 ms a sweep | holds | 99 us and 0.10 us |
| (c) "30 to 1,000 times below shape 10" | slip | 30 is at 10.5 |
| (e) revises dec-B636's "fractional rows take the step" below the crossover | holds | dec-B636 (ledger, read) |
| (e) about 470 lines and 8.5 hours | unsettled, plausible | the author's estimate |

### Provenance
- **Ran (my code):** `round9/split_b` (output in `run1.out` and `tail.out`), `round9/anyterm_b.py`. I did not read the first referee's files.
- **Read:** the note's diff from round 8, response section 9, `decision.md`, `split.cpp`, `split.out`, `random.c`, the dec-B606 and dec-B636 ledger entries, PSW 2013 Sec. 2, WPS 2014 Sec. 6.
- **Not read:** plan 1a432beaa.

## Round 10, the rule for a try

**Verdict: SOUND AFTER FIXES.** The new bound holds, every try's work is bounded, and the probe follows the rule. One sentence in the argument needs a step it does not state: as written, its conclusion does not follow from the numbers it gives, though it is true.

### The fix
**The "below 2^-53 while E <= 1" sentence needs the slack in the constant terms (low; the note, the paragraph on deciding the fraction's tries, step (1)).**
- At 9 <= y < 1 + 2/phi the upper end is the constant terms + E + (phi + 1/2) log y - pi^2 y/2.
- If E <= 1 is simply added to Theorem fzero's 3.65, then at y = 9 the bound is 3.65 + 1 + 1.5 log 9 - 4.5 pi^2 = -36.47. That is above log 2^-53 = -36.74, so the claim does not follow as written.
- It is true because of slack. In this range phi < 1/4, so phi log 2 pi <= 0.46, and the constant terms total at most 1.998 (ran, at y = 9). Hence 3.65 holds whenever E <= 1.65.
- State that. The cutoff then becomes (1.3e-54/1.65)^(1/3) = 9.2e-19, so the stated 1.1e-18 stands.

### 1. The new bound, by hand and numerically
**By hand:**
- E = y 2^-phi Lambda_n /(2 phi) e^{phi phi_f - 3 pi^2 y/2}, with n = ceil(2/phi) <= 2/phi + 1.
- So n(n+1) <= (2 + phi)(2 + 2 phi)/phi^2 <= 12/phi^2, which gives Lambda_n <= 24 pi^2/phi^2.
- With 2^-phi <= 1 and e^{phi phi_f} <= e^{phi_f}, this gives E <= 12 pi^2 e^{phi_f} y phi^-3 e^{-3 pi^2 y/2}.
- y e^{-3 pi^2 y/2} decreases past 2/(3 pi^2), so the value at y = 9 bounds the whole range.
- The cutoff follows from E <= 1, that is phi^3 >= 1.3e-54.

**Numerically** (`round10/ebound_b.py`, 50 digits, output in `ebound_b.out`):

| Quantity | Result | Needed |
|---|---|---|
| phi_f | 2.18851833 | matches the note |
| 12 pi^2 e^{phi_f} 9 e^{-13.5 pi^2} | 1.29699e-54 | <= 1.3e-54 (margin about 2e-4 relative) |
| Exact E over the bound, grid of phi from about 1e-20 to 0.25 and y from 9 to 1 + 2/phi | at most 0.058 | <= 1 |
| Cutoff for E <= 1 | 1.091e-18 | about 1.1e-18 |
| 3.65 + 1.5 log 9 - 4.5 pi^2 | -37.467 | < -36.737 |
| Levy tail past 9 | phi/7.520 | phi/7.5 |

So at phi >= 1.1e-18 a try at y >= 9 is undecided only when the 53-bit uniform's interval starts at 0, probability 2^-53.

### 2. Bounded work and the probe (read)
**Each try's work is bounded:**
- Rule (1) costs a few closed forms.
- The series runs only at y < 9. There the least valid m is at most about sqrt(9 phi) <= 3, and the term limit is 64.
- Anything left undecided is a counted close call that keeps the old value.
- At y < 9 the terms e^{-n(n+phi)/(2y)} pass rounding near n = 26, consistent with the limit.

**`split10.cpp` follows the rule:**
- Past 1 + 2/phi or 9 it rejects on the upper end. It adds E = 1.3e-54 phi^-3 into the log, which is conservative.
- At y >= 9 it makes a close call otherwise.
- The series runs within 64 terms; the largest count seen was 12.

**What the probe leaves unshown:**
- Theorem f(iii)'s lower end never runs. That costs little: at y >= 9, g <= e^{-37.4}, so an accept there needs U below g. Between 1 + 2/phi and 9 the probe accepts through the series, which rule (2) allows.
- It does not use the certified outward rounding. It uses plain log U and the series bracket widened by 8u, not the 53-bit interval uniform or Section 6's charges.
- Under the Levy form it does not form the tilt outward (it multiplies U by e^{sigma y}).
- It covers only |psi| of 0 and 1. The rule reads (phi, y) only, so other |psi| change only the proposal.

### 3. Small statements (by hand)
- **M <= 2^phi e^{2^-21}:** (2cosh(|psi|/2))^phi = 2^phi cosh^phi(|psi|/2), which is at most 2^phi e^{phi|psi|/2}, and phi|psi| < 2^-20 under the Levy form. Holds.
- **Least m:**
  - It solves 2m^2 + (b + 2)m + b - 2bx >= 0, whose root is (-(b+2) + sqrt((b+2)^2 + 8b(2x-1)))/4. Holds.
  - Its approximations hold: sqrt(16bx)/4 = sqrt(bx) when b <= 1 or x is large against b; about 2x - 1 when b is large against x.
  - Checked in `ebound_b.out`: 0 failures in 3,445 (b, x) pairs, b from 1e-10 to 1e6 and x from 1e-3 to 1e10. At each pair the formula's m meets the condition and m - 1 does not.

### Provenance
- **Ran:** `round10/ebound_b.py`, one core, under a time limit. My first run of it hit its 300-second limit and printed nothing; I reran it with a lighter grid, which finished.
- **Read:** the note's diff from round 9 and Theorem fzero's proof, response section 10, `split10.cpp` (its diff from round 9), `split10.out`.
- **Not read:** plan b5440549b.
