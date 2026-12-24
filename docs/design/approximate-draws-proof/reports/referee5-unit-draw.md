# Referee's report: the proof of the new Polya-Gamma unit draw

**Verdict: the proof stands.** I found no wrong step in the argument that the draw is exactly PG(1, psi), that whole-b sums are PG(b, psi), or
that the machine's form is within the stated bound for one draw. It needs repairs of text: two attributions, one incomplete list item, one
missing test, and some small slips. None of them changes the draw. One warning for whoever builds it: do not take the patched file (finding 1).

"Ran" below means my own code, on an x86-64 machine (Linux, gcc 13, R 4.6.1). "By hand" means I redid it on paper. Scripts are in `scripts/unit-draw/referee/`.

## Findings

| # | where | finding | consequence for the draws | repair |
|---|---|---|---|---|
| 1 | R1, and the patch | The patch was made against an older random.c. That file, and the audit's patched trees `tree-all` and `tree-moved`, end the inverse Gaussian loop with `while (result > t)`, which lets not-a-number through. Main has the right test. The patch's hunks for C1 and C3 are already in main under other names. | None if only two hunks are taken. If a patched file were copied, an infinite normal (once in 2^54) would give a result that is not a number, or a loop that never ends. | Port only the exponential and the loop for z < 1/t into main's random.c. Say so under R1. |
| 2 | Theorem 6.3, sums | The bound for a sum is b times 2.4e-9. It is true, but it says little at large b (0.0024 at b = 1e6, nothing past 4e8), and the text's "10^17 draws to see" is for b = 1 only. | None that I can see: this is a weak bound, not an error in the draw. | Add a bound on the shift. At psi = 0, the integral of abs(F' - F) is at most about 1.2e-8 a draw against an sd of 0.20, so a sum moves by at most about 6e-8 sqrt(b) of its sd: 6e-5 at b = 1e6. |
| 3 | Summary table, Lemma 3.5 | "1 - v ... ours" is not new. Devroye (1986), p. 199, in the chapter the author read, lists x^2 <= 4 - 4u as the quick acceptance for x^2 <= -4 log u. With v = x^2/4 that is u <= 1 - v. He gives quick rejections of the same kind. | None | Call both bounds the standard squeeze, with that page. The pair 1 - v + v^2/2 is the next Taylor term. |
| 4 | Summary table, D4 | X = 1/n^2 with n a normal past 1/sqrt(t) is credited to nobody. It is Devroye's (2009, section on J*), and Polson, Scott and Windle use it. | None | Add the row. "Ours" is then only that the mean term joins the same test, which is ordinary rejection from the exponential with one ratio. |
| 5 | R2 | It names t, a, 1.5625 and the polynomial as belonging together, but leaves out 0.0127 (C1), which bounds p(4) at t = 0.64. The bound in R6 also moves with t. And 1.5625 is not needed for exactness: Section 7 says so itself. Only the rounding count uses it. | None at t = 0.64. Someone who moved t by this list could get a wrong choice of piece for z >= 4. | Add 0.0127 and R6's 0.9942 to R2, and mark 1.5625 as needed by Theorem 6.3 only. |
| 6 | Tests, R5 | R5 says a refusal goes back to the choice of piece, but no listed test sees that error. It moves the distribution function by at most 1.4e-4 (at 5). I planted it: a chi-square on 1000 cells at 1e9 draws misses it, and the count below 0.64 catches it (z = -12.3 at 5). | None in the present code, which is right. | Add a scripted test: refuse a tail proposal, then give a uniform that must choose the head. |
| 7 | Theorem 4.2 | "At least 0.9991" is in the statement but rests on a grid. | None | It can be proven. My Arb enclosure on z in [0, 20] gives acceptance >= 0.9991973. Past 20, cosh(z)Q <= 1 + exp(-2z) and cosh(z)P < 1e-49. |
| 8 | (F3), Prop. 6.1(d) | c0 is just above 2^-33, not just below (by 2.7e-20), and 2^-27 c0 is just above 2^-60. | None | Change the two words. |
| 9 | Lemma 6.2 | "Only if the threshold is in the closed cell of V'" gives 2 cells, not 1, when the threshold is a multiple of 2^-32. The bound 2^-32 is still true, since only the upper cell can differ. | None | Use half-open cells for that step. |
| 10 | (F3), Prop. 6.1(a) | "Whatever generator it calls, a uniform is always in (0,1)" is false for a user's generator that returns not-a-number: neither test in `truncateToUnitInterval` catches it, and D4 then never ends (by reading). | None for the package's generator. The draw today has the same flaw. | Add "that returns a number". |
| 11 | Sections 5 and 8 | "The normal is by inversion, nothing is kept" holds for every Polya-Gamma draw. Some of Section 8's draws (`drawAugmentation`, for probit, ordinal, aft and Student-t) run on R's own generator, where the user may choose Box-Muller, which keeps a second normal. | None: that normal is independent of all later uniforms. | One sentence in Section 8. |

## 1. Statements, by hand

All hold: Lemmas 2.1 to 2.3, 3.1 to 3.7, 4.1, 5.1 and 6.2 (with finding 9), Theorems 4.2, 5.2 and 6.3, Propositions 6.1 (with findings 8 and 10),
8.1 and 10.1, and the GS, truncated normal and slice arguments. I redid each transform, derivative, Jacobian, ratio and bound, and the count in
Theorem 6.3 (1 + 5.012 x 1.757, over 0.9991, is 9.82).

Numbers I recomputed (`bounds.py`, `quad2.py`, Arb and mpmath):

- abs(p - ptilde) <= 1.39797e-7 on [0, 4], by a mean-value enclosure on 2^19 intervals. The text has 1.3980e-7.
- p(0) = 0.577697, p(4) = 0.01260320, p(9.24) < 2^-33.
- Acceptance of D4: 0.89504 at z = 0 and 0.56943 at 25/16. D5: 0.64133 at 25/16. Section 10's form: 0.63621.
- P and Q against quadrature: relative gap below 1e-24 to z = 9. At z = 20, where P is 1e-50, the quadrature's own error is 6e-10.
- (F2): over 20,000 points each, R's qnorm is within 2^-50.4 and the package's log pnorm within 2^-50.0. The text allows 2^-48.

Edges (`edges.cpp`, scripted uniforms through the package's source with the patch): an infinite normal is drawn again; uniforms of 0, 1, 5e-324 and
1 - 2^-53 give finite values in range; the head never passes 0.64; the final test accepts at 0.9945 and refuses at 0.9947 either side of
rho(0.64+) = 0.99458; 1e154 draws, the next double and -1e300 return the mean, and a psi that is not finite returns not-a-number. From 13 to 1e8
the mean and variance are right (4e6 draws each).

## 2. Independence

No uniform decides two things. In the code, each comparison settled early uses the one uniform drawn for it, a refusal draws a new uniform for the
piece, and nothing is kept between calls (`gammaState` holds constants). Each loop's end depends only on what has been read, so Lemma 5.1 applies.

## 3. The text against the code

I put the two hunks into main's random.c and compared it with my transcription of the text on one uniform stream: 5.4e7 draws at 18 values of psi
(0 to 1e154, both sides of 3.125 and 8), all equal to the last bit, with the same uniforms read (`same.cpp`). No step of the code is outside
the proof. R1 to R9 suffice for this build, given that the rest of main's draw stays as it is; finding 5 matters only if t is moved.

C1, C2 and C3 against the exact comparison in 128-bit arithmetic (`decide.cpp`): 7.9e7 decisions, most with uniforms within 1e-2 to 1e-14 of a
threshold or on a bound's edge. Every one that differed had its uniform within 3.1e-16 of the threshold, which is rounding.

## 4. Papers

Read for what the proof leans on; each says it: Devroye (2009), Lemma 1, the bounds and t = 0.64; Polson, Scott and Windle (2013), equation 6,
Proposition 2 (0.99919 at 1.378) and Algorithms 1 to 3; Robert (1995), Lemma 2.2, Proposition 2.3 and Table 2.1 (0.760 at 0); Devroye (1986), IV.4.3.
Not read, as the author also says: Ahrens and Dieter (1974, 1982), Michael, Schucany and Haas (1976). The first and third are proven in the text. Only the
statement that GD is right as published rests on the second (doi 10.1145/358315.358390, as the text gives it; would be
`ahrens_dieter-1982.pdf`), and replacing the exponential does not need it.

## 5. Simulation

Test and rule fixed beforehand in `scripts/unit-draw/referee/PLAN.md`. The exact distribution function comes from inverting the Laplace transform numerically on Talbot's
contour at 70 digits (two contours agree to 7e-23): no series, no density, no truncation point. 1e9 draws at each psi, chi-square on 1000 equal cells
(999 df), and z for the count at or below 0.64.

| abs(psi) | 0 | 0.5 | 1 | 2.5 | 3.12 | 3.13 | 5 | 12 | 40 |
|---|---|---|---|---|---|---|---|---|---|
| transcription, chi-square | 1022 | 966 | 980 | 987 | 1051 | 948 | 1036 | 978 | 997 |
| its z at 0.64 | 0.12 | 0.76 | 0.40 | 0.04 | -0.85 | 1.38 | -1.12 | -0.81 | - |
| package source with the patch, chi-square | 937 | 1032 | 996 | 951 | 1038 | 952 | 970 | 1017 | 1028 |
| its z at 0.64 | -0.08 | -0.23 | -0.50 | -1.67 | -1.35 | -0.44 | 1.28 | 0.59 | - |

The least p-value is 0.095; the rule was to fail below 0.0028. **It passes.** (At 40 no mass is left above 0.64.) The chance of the tail and the outer
acceptance also agree with the exact ones.

The head alone, 1e9 draws each, against its own distribution function: chi-squares 939 to 1085 at z = 0, 0.5, 1.25, 1.5624 (D4) and 1.5625, 2.5, 6, 20 (D5).
The largest (p = 0.03, at 0.5) was run again with a new seed at 2e9: 990.

Planted errors, 1e9 draws each:

- **Rate 1.80 in E/lambda, 1.8042472 in n - lambda:** seen, chi-square 2387 at 0, 3127 at 2.5, 3362 at 3.12.
- **Every proposal accepted:** seen, 2550 to 2996 at 0, 2.5, 3.12 and 5. Not at 12 (955), where it moves the distribution function by 5e-6 only.
- **A refusal goes back to the same piece:** seen by the count at 0.64 at 0.5, 3.13 and 5 (z = 4.3, -6.0, -12.3). Not at 1 (z = 2.5, p = 0.012).

These sizes match the exact power worked out beforehand (`power.py`).

## 6. Published or new

The published rows are right, apart from finding 4. Of the four "ours": the first bound of Lemma 3.5 is published (finding 3); the combined test, the polynomial and
the constant 0.99 are routine uses of rejection and squeezing. I found none of those three for this draw in the papers above, in the
`polya-gamma` (Rust) or `polyagamma` (Python) sources as a search tool quoted them to me, or in one web search. That is a short search, not proof of novelty.

## Not checked

- The author's scripts, timing tables and "seen at 4e6" scores.
- Sums at b > 1 and the other draws that take the exponential, by simulation; I checked those arguments by hand only.
- GD's constants, Devroye (1986) outside chapter IV, and whether the 1974 and 1976 papers say what is attributed to them.
- Any build other than gcc on x86-64: no arm64, Windows or fused multiply-add run.
- Theorem 6.3's constants by computation; they were checked by hand, and 1e9 draws cannot see 2.4e-9.

## The repairs

Second reading, of the author's repaired text (`unit-draw.tex`) against the first. I compared the two PDFs word by word: every change
belongs to one of the 11 findings, and nothing else moved.

**The proof still stands. Ten repairs are right as they are. Corollary 6.5 is right for what it states, but its text needs two changes.** Neither changes the draw.

| finding | verdict |
|---|---|
| 1 (R1), 5 (R2), 8 (c0), 10 (user's generator, F3, 6.1(a), R7) | right |
| 2 (sums) | right for omega'; two changes to the text, below |
| 3, 4 (credits) | right. Each of "ours" is now called routine, which is fair |
| 6 (test row) | right. By my own series the chance of X > t moves by at most 1.48e-4 (at 4.6), 1.45e-4 at 5 and 5.7e-5 at 0 |
| 7 (0.9991) | right, and now proven: see below |
| 9 (Lemma 6.2) | right. The half-open cell holds in both orders, for <= and for <, and for c0 in the first cell |
| 11 (R's generator, Section 8) | right |

**The enclosure behind 0.9991.** The script evaluates cosh(z)(P + Q) at each midpoint and its derivative over the whole interval, in balls, on 40,000 intervals
that cover [0, 20]. That is a proof. It gives 1.0008035, and my own closed-form derivative gave 1.0008033. Past 20, cosh(z) Q = (1 + e^-2z) G <= 1 + e^-40, and
cosh(z) P <= (pi / 2K) e^(z - Kt), which falls for z > 1/t and is 4.4e-50 at 20. Both hold.

**Corollary 6.5.** I redid each step by hand and the numbers by my own code (`scripts/unit-draw/referee/repairs.py`, laptop, a few seconds). All hold: the split of the integral; the
range (t + 22.9/K) / 4; 1.12e-8 and 5.49e-8 at 0; f <= (1 + e^-2z) h, since a0^R / a0^L is 0.18 at 3.64 and falls; the concavity; the outside part
(1.3e-17 of the range); the variance; 7.17e-8 at 18.6 falling to 4.09e-8; and the coupling with its sqrt(b).

*Change 1: the grid need not be a grid.* The proof and the appendix say plainly that the part below 18.6 is a grid, but the corollary itself does not. It can be proven from the
same grid. The bound on the integral falls in |psi|, as K grows. So does the sd, as d var / d(psi^2 / 2) is minus the third cumulant, which is positive for a sum of gammas.
So on each step the ratio is at most its numerator at the left end over the sd at the right end. The largest of these is 7.64e-8 (step from 18.59).

- In the proof, replace "Below 18.6 it was evaluated in steps of 0.01: 5.5e-8 at 0, and at most 7.7e-8." by:
  "Below 18.6 both the bound and the standard deviation fall in |psi| (the variance's derivative in psi^2/2 is minus the third cumulant, which is positive for a sum of gammas).
  So on each step of 0.01 the ratio is at most the bound at the left end over the standard deviation at the right end: at most 7.7e-8 on every step. At 0 it is 5.5e-8."
- In Appendix A, replace "The largest ratio below |psi| = 18.6 in Corollary 6.5 is from a grid." by:
  "The largest ratio below |psi| = 18.6 in Corollary 6.5 is from both ends of each step of 0.01, in double precision."
- `referee_checks.py` should then compute that ratio, not the one at the grid points.

*Change 2: rounding is left out.* The corollary is about omega', not the value returned, which is (1 + epsilon) omega' (Theorem 6.3). Calling it "a machine sum" hides that. The
allowance of 1e-11 of the mean is about 1e-11 sqrt(b |psi| / 2) sds, which passes 8e-8 sqrt(b) at |psi| above 1.3e8. So "at every psi" is not true of the returned sum in units of its sd.
It does no harm: the value is still within 1e-11 of itself, relatively.

- After the corollary's last sentence, add:
  "This is before rounding. The sum returned also carries the factor 1 + epsilon of Theorem 6.3, with |epsilon| at most 1e-11 + b 2^-53. In standard deviations that is
  |epsilon| sqrt(b |psi| / 2) at large |psi|, more than the bound above once |psi| passes about 10^8; relative to the sum it stays |epsilon|."

Not checked again: anything the repairs did not touch. I did not rerun the author's script; I read it and its output.
