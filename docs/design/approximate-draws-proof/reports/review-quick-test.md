# Review: pg-quick, ac255cabe on d69433043

**Verdict: LAND after fixes.** All fixes are comments, documents and one test. No line of code that runs needs to change. The proof covers the
code, both unrefereed proofs hold, and nothing moves on my own build.

Fixes: F1 (comments now false), F2 (a test for the call), F3 (one number in the proof). F4 to F8 are small.

"Ran" and "read" below are mine. What I took from the author or the referee is marked so.

## Findings

**F1, medium: five statements say a row takes its cheapest draw, or give the old cost of a try.** The new comment at the edges in pgdraw.hpp
admits they leave some rows to a slower draw. These still say otherwise (read):

| where | what it says |
|---|---|
| pgdraw.hpp, `unitsCostLess` | "Whether a whole shape's units cost less than one rejection try" |
| pgdraw.hpp, `rejectionCostsLess` | "Whether one rejection draw ... costs less than the draw the row ... would take" |
| pgrows.hpp, header after case 5 | "Each case takes the rows it draws at the least cost, to within round edges" |
| pgrows.hpp, `kTryPollCharge` = 16 | "about what one costs at the shapes the rule gives the rejection draw"; a settled try now costs about 1 unit (the author's count) |
| approximate-draws.md, "Cases 3 and 4"; benchmarks/README.md, pg_region | the edges "read off" a table whose rejection column was timed without the test, which neither says |

The charge of 16 moves no draw. It only asks the run whether to stop more often than the 3 to 8 ms `RefreshPoll` states.
Fix the words and leave the value. Alternative: set it to 1 or 2; not needed here.

The comment at the edges is true. It is not useful enough to a reader who never saw the old cost: it opens with costs that are no longer
paid, draws "So the rejection draw is the cheaper from ..." from them in the present tense, and corrects itself in the last sentence. Suggested:

> Round numbers, set where one draw's time met the other's with every try decided on its enclosures: 6 to 20 units a try. decideQuickly
> settles most tries for about one unit, so the rejection draw is also the faster at some rows the edges leave to the other draws.

Then keep the sentences on the mean tries and on large shapes.

**F2, medium: the wrong tilt at the call passes every test, and a cheap test closes it.** `drawRejection` passing `false`, `!levy` or a psi of
0 to `decideQuickly` survives the pgdraw suite; `false` also survives pgrows (ran). So does passing `false` to both tests, a gap that was there
before this branch. The word source is a template argument, so a test can choose the uniform: at b 1e-5, just inside the Levy
form, take the first normal near 0.001 and a uniform halfway between e^-s g and g. The draw must then take 2 tries. My version, `protoLevyAtTheCall` in proto.inc, is
35 lines and needs no search for a seed. It passes on the branch and catches all four faults. Passing `true` survives it, and only costs time.

**F3, low: a sum in quick-test.tex is wrong, harmlessly.** Section 4, "An accept": e is "the sum of e_1 and the errors above, at most 6,300 eps at
b <= 1". But e_1 is 4,710 at every b, and with 4,200 that is 8,920. The 6,300 uses the 2,000 that Section 3 proves at b <= 1. The refereed derivation
has the same slip. The margin is 8,388,608, so nothing depends on it. Fix: let e_1 be 2,010 eps at b <= 1 and 4,710 above. The 7,000 of
the last section then stands.

**F4, low: a build that never calls the test survives** (ran: `testWiden >= 0`). Only its time shows it. A test can compare the draw's processor time
with `decideTry` alone at (.9, 0): the ratio is 0.05 as built and 1.02 with the fault, so a limit of 0.5 is safe even on a busy machine
(`protoCost`, 30 lines, the ratio steady at 0.051 to 0.053 on a bench at load 6). My recommendation: add it if a timed test is acceptable in tests/cpp.
Alternative: leave it to the instruction counts. It is not a condition of landing.

**F5, low: wording of the comment on `decideQuickly`.** "given of the library what interval's functions take" and "The least b there is for
decideTry" are hard to read. Suggested: "given a math library as accurate as pgbounds.hpp assumes" and "The least b is there because
decideTry leaves such a try a close call at b below about 1e-18".

**F6, low: one dropped statement is still cited.** `logMeanTries` in pgdraw.hpp says "to within a relative 2^-48". That was in the old note
only, and bounds.tex does not have it. It affects time alone. Add a sentence to bounds.tex, or drop the figure. Also, "Theorem f(iv)" in
pgbounds.hpp is a label no reader of the PDF sees (it prints as a number): write "bounds.tex, The target's bounds, (iv)".

**F7, low: two loose spots in the documents.** (a) (A2) says nothing about a true result above the largest double for which the library returns a
finite value, and Lemma "A library function's value widened" has no case for it. Extend (i) to every true result of at least 2^-1022 at which
the library returns a finite value. (b) quick-test.tex, reject past y = 3: "terms whose sizes sum to at most 40 + 6y" leaves out
log-gamma's own terms; I get up to 1.7 times that. The error bound drawn from it holds: the enclosure's width is at most 0.03 of it (ran, width.cpp).

**F8, low: who checked the notes is not said.** Each neighbor in approximate-draws-proof/README.md names its referee's report in reports/. These two
do not, and the reports are not in the tree. Recommended: add them as the others are.
Alternative: leave them out, as the author did (his call 8).

## 1. The code against quick-test.tex

I went through it operation by operation (read). It proves what the code does.

- **The loop.** With n the term it forms, the coefficient (n-1+b)(2n+b) / (n(2n-2+b)) and the exponent (2n-1+b)/(2y) are the document's ratio at n-1.
  The decay is e^(-(1+b)/(2y)) times n-1 factors of e^(-1/y). The operations are the document's count: 8 a step besides the exponentials and their products.
- **The two shorter proofs** (Lemmas 2.1 and 2.2) hold: 2n+2+b <= (n+1)(2+b); at y = 3 the first ratio is at most (5/3)e^(-2/3) = 0.856 and later ones 0.652.
- **Lemma 2.3** holds: the constants sum to 3.649 + 0.047 - 13.156 = -9.46, and E at b = 2^-16 is 0.046.
- **Proposition 2.5** holds; I derived the transform and the powers of e^-w again.
- **Rounding.** I get 1,910 eps at b <= 1 and 4,592 above, against the stated 2,000 and 4,700; the tilt within 5; the last logs about 670 against 700. The
  static_assert's 152,000 covers 4,710 + 146,000 + 10 + 1 + 700. I took the 146,000 itself from the referee, who derived it again.
- **Part (b)**: read against `decideTry`, `LeftSeries::firstValidIndex`, `done` and `logGClosed`. The first index, the stop when a term falls below the
  rounding, the closed form asked first, and y = +inf all go as the document says.
- **The ends of the range**: b at 2^-1074, b near 2^52, y where the exponents overflow, and 0 times inf at psi 0 are handled as it says.

## 2. The two unrefereed proofs in bounds.tex

**The widening of a library value: holds.** My derivation: with u = 2^-53, |F - l| <= 4u/(1-4u) |l| <= (4u + 17u^2)|l|. Forming l + k|l| loses at most
(u + 15u^2)|l| and a subnormal rounding. k is 5u + 256u^2, so at least 223u^2|l| is left over. That exceeds 2^-1074 from |l| = 2^-975 on, and below it
2^-1000 covers the rest. The engine's `libraryUp` and `libraryDown` are these operations, fused or not. Ran lib.py: 724,738 checks in exact
rationals against the worst true value each l allows, fused and not, subnormals included: none fails, and the least slack is 0.29 u|l|.
F7(a) is the one case not covered.

**The bias a close call leaves: holds, for keep and for draw-again.** My derivation: an accepted try has density q(g - d), with total 1/M - c. Drawing
again gives that density normalized. Keeping mixes it with staying put, in shares that do not depend on the row's value, so it is the stationary one. The difference from
f is M/(1-Mc) q (Mcg - d), and each part integrates to c, so 2Mc/(1-Mc). It needs Mc < 1, which holds where any try is decided. Ran
bias.py: 2,000 random discrete cases in exact rationals, the identity, the stationarity and the bound all exact.

**The rest is the refereed note's.** I compared the two files word by word (cmp.py, cmp.out). Every other theorem, lemma and proof is the old one but for
labels, the names of the assumptions, dropped history and measurements. The changes of substance:

- The credit to Windle, Polson and Scott moves from Corollary 7 to Corollary 6, which is right (read in the paper), as are the new credits to their Section
  4.3 and Figure 1.
- A one-line reason for the factor 8/3 is new, and right.
- The least-valid-index corollary now stands alone, and its proof is whole without the one it replaced.

Dropped and still cited: F6 only. Both files build with pdflatex, with no undefined reference (ran).

## 3. The tests: 44 planted faults

On an x86 Linux machine, my own build of the head; mutate.py, mutants.sh, mutants.out. "Verdicts" is `testQuickVerdicts`, "draws" is `testQuickDraws`.

| fault | caught by |
|---|---|
| edge at y 2.6, 2.69; least uniform 2^-15; no least b | verdicts |
| past y = 3 accepts | verdicts, draws |
| margin 0 (all, first accept, rejects, later accepts); margin negative | verdicts |
| tilt absent (all, first accept, later accepts), halved, or taken off the reject side | verdicts |
| 1 + b for 2 + b; a wrong exponent; a halved step; two wrong coefficients; odd and even swapped | verdicts, draws |
| every coefficient low by 1e-6 | verdicts |
| edge at y 9; 4 terms; 1 term; always undecided | draws (the share settled) |
| undecided kept as a close call | draws |
| testWiden ignored | `testCloseCallKeeps` |
| `levy` false or inverted, or psi 0, at the call; `levy` false in both tests | **nothing** (F2) |
| the test never called | **nothing** (F4) |
| margin 2^-45 | the static_assert, which I had switched off to plant it; no test |
| edge at y 2.75; least uniform 2^-14; the past-3 step to b 1.5, or not at b = 1; no guard above shape 1, or from 2; 8 or 20 terms; `U.upper()`; `levy` true at the call | nothing, and none gives a wrong verdict: each only costs time or leaves what is proven |

## 4. Checklist

- **My gate.** equivalence.R, bitwise, on my own reference build of the head (pg-quick-review-ref, mode "reference", built after the
  export): 61 of 61 "identical draws (same RNG stream)", no |z|, 61 compared and 0 skipped.
- **The author's gates** (read): library newer than the head, mode "reference"; 61, 19 and 12 scenarios identical, none skipped.
- **The C++ is to the standard**: one function, no state, no second path, plain arguments, thresholds formed only for a try passed on. Test code is
  clear, and stops at the first mismatch. F1 and F5 are the exceptions.
- **User-visible behavior**: none changes, so nothing to trace.
- **Repeated code** (searched src/, tests/cpp and benchmarks/ for `decideTry`, `drawRejection`, `LeftSeries`, and the docs for costs of a try): `drawRejection` is
  the only caller, so every family gets the test through it. The accept-or-keep step has a ratio of two densities and no like series test.
- **Not checked**: the instruction counts, any time, bcf and multinomial on my build, the referee's 146,000 by a second derivation.

**Tier, from the diff: engine, neutral** (src/bartcore/pgdraw.hpp, tests/cpp/test_pgdraw.cpp, design documents). The fixes change no engine behavior, so
the same reviewer can check them.
