# Referee: the cheap test ahead of the exact one

**Verdict: holds, with corrections.** Where the cheap test decides, `decideTry` returns the same verdict for the same
(b, psi, y, U), so no draw changes, close calls included. I found no wrong inequality, no wrong constant that matters, and no
counterexample. The code of section 1 can be built as written. The corrections are to the text and the tests:

1. **What is assumed of the library.** The opening says "Of the library only `exp`. No `log`". That is true of part (A), the
   cheap test being right. Part (B), the equal verdict, also needs `decideTry`'s own `log`, and `log1p` in the closed form. Section 4
   uses both. Say: "(A) needs `exp` alone; (B) needs what pgbounds.hpp assumes".
2. **Statement 4 at b = 1.** Theorem f(iv) covers 0 < b < 1 only. At b = 1 the bound is Theorem f(i), and the engine adds no
   rho term there. The number stands; the citation needs the case.
3. **The test grid misses a wrong edge.** With `y >= 3` planted as `y >= 2.6` the test takes wrong decisions, and the document's grid
   passes it. g(y) at b = 1 crosses 2^-13 at y = 2.6954, and the grid has no y between 2.5 and 2.9. Add y = 2.6 and 2.69 at b = 0.99 and 1.
4. **The test grid cannot see a margin that is small but not zero.** 2^-45 and 2^-40 pass everywhere I tried them. They are not
   wrong there, only not proven (2^-45 nowhere, 2^-40 not above shape 1). Add
   `static_assert(margin >= 152000 * 0x1p-53)`, with the reason in a comment.
5. **A faulty margin makes the test stall, not fail.** At b = 100.5 one undecided try takes `decideTry` up to 1 second in the contour
   evaluator. With margin 0 above shape 1 the grid did not end in 12 seconds. Stop at the first mismatch, or
   keep the shapes of the bisection at 50 or less. This is why the document's own margin faults stop at small shapes.
6. **"Nothing here relies on" Statement 3.** Section 6 does, for its two "harmless" rows. Say so. I rederived it and it holds.

"Ours" and "published" are told apart correctly: the series and deciding by partial sums are published (Polson, Scott and Windle
2013; Windle, Polson and Scott 2014; Devroye); the ranges, the y >= 3 branch, the margin and Statement 3 are the project's own.

## 1. The inequalities, derived again before reading the document's argument

**The terms.** From the density of PG(b, 0), C_n and X_n are as stated, and
t_{n+1}/t_n = (n+b)(2n+2+b) / ((n+1)(2n+b)) e^(-(2n+1+b)/(2y)). The loop's `ratio` and coefficient are these. Holds.

**Statement 1, accept side.** Mine: if t_1 >= 1 there is nothing to show, since g > 0. If t_1 < 1 then e^(-(1+b)/(2y)) < 1/(2+b), and for n >= 1

    (n+b)(2n+2+b) / ((n+1)(2n+b)(2+b)) <= 1,   as (n+b) <= (2n+b) and 2(n+1)+b <= (n+1)(2+b).

So every later ratio is below 1, and g >= 1 - t_1 at every b > 0 with no split at b = 1. The document's four cases are right too,
and shorter as this one. Holds.

**Statement 2.** b >= 1, t_1 <= 1: the same argument. b <= 1, y < 3: every ratio rises in y, and at y = 3 the one at n = 1 rises in b, so it is at most
(5/3) e^(-2/3) = 0.856; at n = 2 it is at most (7/5) e^(-5/6) = 0.61, and smaller after. So all terms from t_1 fall. This
does not use the note. Holds. At b just above 1 the guard on t_1 takes over, so no pair falls between the two cases.

**Statement 3.** Taylor's remainder, the powers of e^(-s) and the change to cosh s + a sinh s all come out as written. The passage time
of the skew Brownian motion has that transform, and it is infinitely divisible, so any power is a transform of a
probability. The integrand is nonnegative and both sides are continuous. Holds, and it proves Statements 1 and 2 again. The identity agreed
to 12 digits at four points of mine.

**Statement 4.** Each term's bound is right: 1.8379, 0.6932, 0.9190, 0.1215, 0.0417, 0.0338. E <= 0.0459 at b = 2^-16 and y = 3 is
right as a bound (the exact E there is 0.0017). The sum is -9.461. On 161 shapes from 2^-16 to 1 and 9 values of y from 3 to 30, the
engine's bound was never above the stated line. Its largest value was 3.174e-5, at b = 1 and y = 3. Holds, against a threshold of 1.2207e-4.

**Statement 5.** e^(-s) g >= g - s as g <= 1. Holds.

**Ranges.**

| where | result |
|---|---|
| b near 0, down to 2^-1074 | 1 + b and 2 + b round to 1 and 2; `firstValidIndex` returns 0 even where 2/b overflows |
| b = 1 and its neighbors | b = 1 takes the first case, the next double the guarded one; both hold |
| b up to 2^52 | products below 2^106; t_1 <= 1 is exactly y <= x_L(b) |
| y tiny | both exponentials 0, no NaN; accepts below 1 - 2^-30, as does `decideTry` |
| y huge, +inf | b <= 1: rejects, as does `decideTry`, whose closed form stops at minus the largest double. b > 1: undecided |
| psi 0, Levy branch | tilt 0. `0 * inf` arises only at y = +inf and b > 1, where the comparison with NaN is false and the guard then returns undecided |
| tilt overflows | +inf, nothing accepted |

The proof never uses the edge of the Levy branch: it holds for any tilt s >= 0.

## 2. Rounding

**The constants, by hand.** 2.01 eps on the exponents (1 + b, then the quotient; 2y exact); 240 operations (4.1 x 36 + 28 + 64 =
239.6); 2,000 eps at b <= 1 (I get 1,910); 4,700 eps above (4,620); the tilt within 5 eps, where a subnormal |psi| y costs 2 of them;
`decideTry`'s operations 3.01 eps and library calls 10.1 eps; its sums 4,200 and 146,000 eps (I get about 4,150 and 144,000);
the logs of the last step under 700 eps. All hold, and all are upper bounds.

**The compiler.** Fusing only drops a rounding, and nothing depends on two roundings agreeing. I built the probe with products
fused across statements, within them, and not at all: no difference in verdicts. Reordering needs `-ffast-math`, which breaks
pgbounds.hpp first.

**At points chosen to be bad** (3,905 of them at 80 digits, one Mac: b within 5 doubles of 1 with y at 3; y at the rounded 1 + 2/b; t_1 within
2^-31 to 2^-28 of 1; b to 2^52). Largest errors, in eps = 2^-53:

| | cheap S_n | proven | `decideTry`'s ends | proven | margin | margin over what the proof needs |
|---|---|---|---|---|---|---|
| b <= 1 | 5.5 | 2,000 | 205 | 4,200 | 8,388,608 | 1,190 |
| b > 1 | 31.4 | 4,700 | 1,595 | 146,000 | 8,388,608 | 55 |

The margin covers the sum of errors by 55 at the least, and by about 5,000 as measured. 1e-12 would be 9,007 eps: enough below shape 1 by 1.3
only, as the document says.

**The library.** I read the table in the cited paper: 0.511, 0.511, 0.521 and 1.50 units for `exp` are right, as are the log-gamma and `sinh`
entries. One limit is not said: the UCRT figure is for Microsoft's own compiler, and R on Windows is built with MinGW, whose
`exp` may be another function. I did not find out which. The package's own test of `exp`, `log` and `log1p` is what covers Windows.

## 3. The exact test cannot say the opposite, and does decide

- **The uniform's ends.** U- = k 2^-53 is exact. An accept gives U+ <= g e^(-s), so `decideTry` cannot reject, which needs g e^(-s) <= U-.
  A reject is the mirror image. k = 0: the cheap test never rejects, as its even sums are above -5,000 eps and the margin is
  8 million; its accepts agree. k = 2^53 - 1: it never accepts, as its odd sums are at most 1 + 5,000 eps.
- **It reaches the same sum.** The three points the document names all hold. First index: 0, or 1 when b <= 1 and y is
  within rounding of 1 + 2/b, where S_1 and later sums count all the same; as claimed at all 3,905 points. Stall: only after
  two valid sums, so the bracket is then at most 9 eps wide before rounding. Budget: the cheap test stops at n = 6; past y = 3 the stall comes by n = 28.
- **The closed form first** (b > 1 and y >= 1 + 2/b): a valid enclosure, so it decides rightly or not at all, and cannot make
  the intersection with the series empty.
- **Past y = 3 and b <= 1**: `decideTry` rejects on each of its three routes. The lower limit on b is needed, at b about 1e-18 and y >= 9.

**Run**: 65 million tries at my own points (three compiler settings) and 57,000 on the document's grid, with uniforms at the cheap test's own
edges and two neighbors each side. It decided 41 million; `decideTry` agreed on every one.

**The cited note.** Theorems "left", f(i), f(iii), f(iv), "f_0 <= a_0" and "Outward rounding", and Corollaries "from the second term" and "from any
term", are in s2-bounds.tex and say what they are cited for. The referee history is as told; I read the first referee's report, not
the second referee's. I read those statements and the proofs of the left series and of "f_0 <= a_0", and did not referee f(iii) and f(iv) again.

## 4. Assumed without saying so

1. Round to nearest, and subnormals kept. A library loaded in the same process that turns on flush-to-zero would break this. The
   interval code has the same weakness.
2. `exp(-inf)` = 0 and `exp(-0)` = 1 exactly.
3. The interval code is right as code, not only as mathematics: `meet`, `nextafter` and log-gamma's enclosure at b >= 1.
4. The two 32-bit words are uniform, so that k < 2^53. This is the Mersenne Twister, as today.
5. b > 0, and `drawRejection` has already taken y below the smallest double.
6. A row's result depends on `decideTry` only through its verdict. True: `drawRejection` drops the counts of terms.
7. `U.thresholds()` must still be formed for the tries passed on. It is best formed only then, as it takes two logs.

## 5. Would the tests catch it?

Run by me on the document's grid (b to 1e4; margins above shape 1 to b = 50), and on my own points where that let one through.

| fault | caught |
|---|---|
| margin 0: accept side, reject side, above shape 1 only | yes, all three (but see correction 5) |
| margin 2^-50 | yes |
| margin 2^-45, 2^-40 | **no** (correction 4) |
| verdicts swapped at the first test | yes |
| tilt halved | yes |
| a coefficient wrong by 1e-4 at n = 2, by 1e-2 at n = 3, by 10 percent up or down at n = 4, by 10 percent down at n = 5 | yes |
| every coefficient wrong by 1e-6 above shape 1 | yes |
| the last coefficient 10 percent too large | no: harmless, it only rejects less |
| `y >= 2.6` for `y >= 3` | **no, and it decides wrongly** (correction 3); my points caught it |
| `y >= 2.75`; threshold 2^-14; limit on b at 1e-17; guard at 1 + 2^-30; 12 terms | no: no wrong verdict on my grid either |
| U+ for U- in the test | no: 1 eps against the margin, harmless |

The third part, the share of tries settled, is needed and is there: without it a test that always says undecided passes.

## 6. Not checked

The instruction counts of section 6, the whole draws of same.out, any time, and any library but this Mac's. The whole draws have no result above shape 1e4;
my verdicts cover shapes to 2^52, so I do not think more is owed.
