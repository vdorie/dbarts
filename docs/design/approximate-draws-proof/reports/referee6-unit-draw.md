# Referee: the unit draw's proof with the ziggurat and the strips (unit-draw.tex, the version of 2026-12-24)

## Verdict: stands after repairs

I found no error in a theorem, a lemma or a bound, and none that changes a draw. The ziggurat (Lemma 3.6, `lem:zig`),
the strips and the exponential beyond them are exact in real arithmetic. The machine bounds hold: 2.4e-9 in
distribution, 4.3e-12 for the smaller root, under the theorem's 1e-11. Six statements about the proof need repair.
Finding 1 is a requirement the shipped code does not meet as it is worded.

Everything below I read or ran myself unless it says otherwise. Line numbers are of unit-draw.tex.

## Findings (all wording; no consequence for the draws)

1. **R9 (`r:bits`, line 668) is false of the shipped strips.**
   - Statement: "No random bit gives both ... a strip's number and the height in it."
   - `simulateNormalByStrips` takes both from one product, n0 W: the whole part and the fraction. n0 (2 to 490) is
     rarely a power of 2, so the same bits enter both. They are independent because W is uniform, as Section 8 says
     (lines 628-629), not because they share no bit.
   - Consequence: someone holding the code to the list would call it wrong, or "repair" it.
   - Repair: "No random bit gives both a layer of the ziggurat and the place in it. A strip's number and the height in
     it are the whole part and the fraction of one n0 W, or come from separate bits."

2. **The appendix's opening (line 729) is out of date.**
   - Statement: "Two bounds in the proofs come from these computations and not from an argument on paper ... The rest
     checks what is proven."
   - Lemma 6.3 (`lem:mnormal`) now takes from `normal.py` the 2.7e-13, the shares 0.0147 and 0.00026, the 1.007 tries
     and "m within 3". The strips paragraph takes the 0.5 acceptance. These are computed, not proven on paper. They are
     finite checks of 256 layers and 1,249 cells, not enclosures over intervals.
   - Repair: "Two bounds ... are enclosures over intervals: ... . Lemma 6.3 and the strips also take numbers from the
     tables, by `normal.py`, each a largest value over every layer, strip or cell. The rest checks what is proven."

3. **(F2) (lines 390-391) calls the package's own function a library's.**
   - Statement: `ext_pnorm` within 2^-48, "assumed of the libraries, not read from the package".
   - `ext_pnorm` is src/external/pnorm.c, in the package.
   - The assumption looks true: the largest error is 0.18 of 2^-48 over 7,201 arguments the draw can form.
   - Repair: "The first three are assumed of the platform's library, the last of the package's src/external/pnorm.c,
     which is R's code."

4. **One number measured on the earlier draw has no label (line 759).**
   - "The form of Section 10, 2e7 draws each: chi-squares 162.7 to 233.7" sits in the `shipped.sh` item, "the package's C
     source as it is". It is `sim-alt.out`, from `build.sh`, on the source of 324dfc7c4 with normals by inversion. Its
     columns from |psi| = 3.2 on use that normal.
   - Repair: move it to the last item, or add "(`sim-alt.out`, with the normal by inversion)".
   - The four further runs at psi = 0 are also from the old program, but no normal is read there. The old and new
     tables agree to every digit up to |psi| = 3.1. No label is needed.

5. **R9 and R10 have no row in the table of tests (lines 676-701).** R1 to R8 each have one.
   - Repair: a row "R9, R10 | tests/cpp/test_normal.cpp: the tables against their equations; scripted bits on either side
     of every layer's and strip's edge and of the density", with a note that these errors were not planted in the copy.

6. **The strips on R's own generator rest on an unstated assumption (lines 612-614, 629).**
   - "W uniform from 64 bits" is stated for any generator. `dbartsDrawLatents` runs these draws on R's `unif_rand`, two
     uniforms' leading 32 bits each. I checked R's seven generators: both Knuth ones carry 30 bits (64 of the 256 last
     bytes occur); the rest fill all 32.
   - Consequence: for a user who chose a Knuth generator, a coarser grid of about 2^-30, no wrong distribution. The
     ziggurat is never paired with such a uniform: `ext_rng_createDefault` pairs it with `norm_rand`.
   - Repair: add "On R's generator W is the leading 32 bits of two uniforms. R's Knuth generators give 30, which
     costs resolution only."

Smaller points:
- Line 482: "under 5e-15" times 1.007 is 5.04e-15, and the value's 2.4e-15 comes on top. The lemma's 1e-14 holds, but the
  text leaves the reader to add them. Write "under 5.1e-15 a normal; with the value's 2.4e-15, under 1e-14".
- Line 554: P(N^2 > 77.1) is 1.63e-18, not 1.7e-18 (that is the old 8.774 squared). Write "under 1.7e-18".
- (F4) relies on a signed right shift and a conversion that C leaves to the compiler. gcc and clang do what (F4) says
  (checked on compiled code, negative places included). One clause in (F1) would cover it.
- `referee_checks.py`, line 21: "the interval that holds every value of omega'" is no longer true from z = 9.3 on.

## 1. The changed statements, by my own route

- **Ziggurat.** Layers disjoint, area 2A each, cover the region under the density: holds. Layer 0 as a rectangle of width
  A / phi(R): the split R / w0 is right, and the tail's sign is fair. The tail's step matches Marsaglia and Tsang's.
  Layer 1 has inner edge 0, so it always goes to the density, in the lemma and in the table.
- **Edges.** J = -2^53 (the only place at -1) is possible and is handled. A place of 0 gives 0, sign included. A fine
  uniform lies in [2^-53, 1 - 2^-53], so no log of 0. The largest normal is 12.22583, its square 149.471, so the 12.23
  and 149.6 hold.
- **Lemma 6.3.** I rederived 3.1 u w, the 10 places, (4.2 w^2 + 8.1) u + 6 u, the tail's 40 u y exp(-y) and the value's
  chance. All hold.
- **Smaller root (d).** (5 + 5m/2)(2 + m) + 3 = 13 + 10m + 5m^2/2, below 4(2 + m)^2: holds. log x1 moves by at most as
  much as log mu or log Y: holds.
- **Theorem 6.4, two-root path.** Choice of root, landing, acceptance and value hold. The path's total is 4.14 2^-32 +
  1e-11, below the stated bound by 1.4e-9.
- **Corollary 6.6.** It no longer needs every value inside the interval. The new argument (concave distance, N^2 < 2 y0)
  holds.
- **Strips.** Equal areas and the tail's equal share make every unit of area equally likely: holds. V / r_j reused for x:
  holds, only for strips past j0 + 1, as the code has it. The code's first two strips take a new uniform for x.
- **Strips, edges.** A bound at -2 is in cell 0; -2 - ulp takes the normal; L - ulp is in the last cell, in the last
  strip; L takes the exponential. A bound in [-2^-53, 0) is taken as 0, as the text says. No other edge lies within
  3e-5 below a cell's start, so no other bound can be put in too high a strip by rounding.
- **Limits.** Least acceptance 0.5 (at L), and 0.5^1001 = 4.7e-302: holds.

## 2. The assumptions against the code

I read `ext_rng_nextTwisterWord`, `ext_rng_nextTwoWords`, `ext_rng_nextFineUniform`, `ext_rng_simulateContinuousUniform`,
`simulateZiggurat`, `simulateNormalTail`, `simulateNormalByStrips`, `simulateNormalByExponential`,
`simulateTruncatedInverseGaussian` and the draw itself. (F1), (F3) and (F4) are true of them. No floating-point operation
is left uncovered but the shift noted above. Fusing only drops roundings here. The results below are the same with
fusing on and off, except that the smaller root's error is smaller with it.

## 3. The other uses of the normal

- Two-root step: argument redone, holds. Gamma, shape at least 1: needs only a standard normal; survives.
- Section 5 (nothing carried over): survives; no normal is kept, and bits 8 and 9 of the word are unused.
- Section 10 (inversion as an alternative head): its own quantile, not the package's normal; survives.
- `checks.py`, `referee_checks.py`: use exact functions, not a normal draw; survive. `rounding.py` was extended to 12.23.
- `mutants.out`, `sure.py` and the times are labeled. `sim-alt.out` is not (finding 4).
- The folder's other proofs (texparts, s1-evaluator, nonlean) use no property of how the normal is made.

## 4. The papers (read: Doornik; Marsaglia and Tsang, sections 1 to 3; Chopin, section 2; Robert, Table 2.1)

- Doornik's own programs use two random numbers. Splitting one longer integer, 7 bits for the box, is his remark in
  section 4. "With the bits as Doornik takes them" is fair.
- Chopin: strips of one area, the reuse of u and the look-up by cells no wider than a strip are his. He takes the tail by
  Devroye's exponential and stops 20 strips short of the end. Robert's exponential and running the strips to the end
  are the package's. The note's "as the package cuts them" covers this.
- Robert's Table 2.1 gives 0.760 at 0, rising. It is about 0.96 at L, so "at least 0.76" holds.

## 5. My own numbers

`replay.c` includes the package's random.c and randomNorm.c whole, feeds chosen bits, and finds by bisection where each
compiled comparison turns. `verify.py` solves the ziggurat and the strips afresh and compares at 260 bits. Four builds:
gcc 13 with fusing off, gcc default, gcc -O3 -march=native with fusing on, clang.

- Tables: all 768 ziggurat numbers, 1,467 strip numbers and 1,249 cells are the exact value rounded once.

| bound | points | largest error / bound |
|---|---|---|
| (d), 4 (2 + m)^2 u | 60,000 | 0.394 (0.278 fused) |
| (d), 4.3e-12 | 60,000 | 0.274 |
| wedge, each layer's own bound + 2^-52 | 12,240 | 0.445 |
| wedge, 2.7e-13 + 2^-52 | 12,240 | 0.289 |
| point, 3.1 u w | 11,836 | 0.920 |
| first test, 10 places in all | 512 | 0.399 |
| tail's test | 4,000 | 0.500 |
| tail's value, 2e-14 | 3,999 | 0.065 |
| exp, log, pow against 2^-50 (glibc) | 20,000 each | 0.125 |

- Strips: threshold and point within 5.2e-16 at 5,557 and 8,836 points.
- Chance that a try is decided otherwise: 2.6e-15 summed layer by layer, 4.5e-15 by the note's flat bound (it says 5e-15).
- Planted errors, both caught: one height moved by 20 units in the last place (ratio 1.92, at that layer), and a factor
  1 - 2^-49 on the root (ratio 2.44).
- The note's own runs: `shipped.sh` with gcc 13 on x86-64 reproduces its three `.out` files byte for byte, as the note
  claims. So do `normal.py`, `rounding.py` and `referee_checks.py`. The note builds with pdflatex.

## 6. README and labels

The README's sentence is accurate: it says the referee's check was of the note of 2026-12-23, whose normal was by
inversion, and that the ziggurat and the strips came after. It should now name this review. Its commands for
`shipped.sh`, `normal.py` and `pgbench` work. Labels: only finding 4.

## Not checked

- (F2) on the arm64 Mac's library; mine is glibc on x86-64. The Mersenne Twister as a random source.
- The unchanged parts beyond where the normal enters; `checks.py` was read, not rerun.
- Machine bounds for draws other than the unit draw: the note claims none for the gamma or the draw between two bounds.
- Marsaglia (1964) and both Ahrens and Dieter papers: the note says it did not read them, and nor did I.
- By the way, not a finding on the note: past a bound of about 1e154 sd, `simulateNormalByExponential` overflows and
  returns not-a-number (seen at 1e160).
