# Independent check of the Q_k table: Q_k = sum_{j>=2} (pi^2 (j-1/2)^2)^-k = pi^-2k zeta(2k, 3/2) (Hurwitz, no
# cancellation), in rigorous ball arithmetic (python-flint arb), against the document's closed form
# (2^2k - 1) zeta(2k)/pi^2k - (4/pi^2)^k at 250 and at 60 digits (mpmath), and the direct sum.
import os
import sys
from fractions import Fraction
import flint
from flint import arb, ctx
from mpmath import mp, mpf, zeta as mzeta, pi as mpi

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # the model, target.py

ctx.prec = 700
PI = arb.pi()


def Q_arb(k):
    return arb(2 * k).zeta(arb(3) / 2) / PI ** (2 * k)


def closed(k, dps):
    with mp.workdps(dps):
        return (mpf(2) ** (2 * k) - 1) * mzeta(2 * k) / mpi ** (2 * k) - (4 / mpi ** 2) ** k


def arb_to_fraction(a):
    m = a.mid().man_exp()
    man, ex = int(m[0]), int(m[1])
    return Fraction(man) * (Fraction(2) ** ex if ex >= 0 else Fraction(1, 2 ** (-ex)))


def nearest_double(fr):
    # float(Fraction) is correctly rounded in CPython
    return float(fr)


def dd_nearest(fr):
    hi = float(fr)
    lo = float(fr - Fraction(hi))
    return hi, lo


worst60 = []
bad = 0
for k in range(1, 65):
    qa = Q_arb(k)
    assert qa.rad() < qa.mid().abs_lower() * arb(2) ** -300, k
    fr = arb_to_fraction(qa)
    c250 = closed(k, 250)
    c60 = closed(k, 60)
    mp.dps = 300
    exact = mpf(fr.numerator) / mpf(fr.denominator)
    rel250 = abs(c250 - exact) / exact
    rel60 = abs(c60 - exact) / exact
    d_ok = float(c250) == nearest_double(fr)
    dd_ok = (lambda h, l: (float(c250), float(c250 - mpf(float(c250)))) == (h, l))(*dd_nearest(fr))
    d60_ok = float(c60) == nearest_double(fr)
    if not (d_ok and dd_ok):
        bad += 1
    worst60.append((k, float(rel60), d60_ok))
    if k <= 3 or k % 8 == 0 or k in (44, 45, 46, 47, 64) or not d60_ok:
        print(f"k={k:2d} Q={float(exact):.6e} rel(250-digit closed form)={float(rel250):.1e} "
              f"rel(60-digit)={float(rel60):.1e} double ok={d_ok} dd ok={dd_ok} 60-digit double ok={d60_ok}")
print("tables (double, double-double) from the 250-digit closed form wrong at", bad, "of 64 k")
first_bad60 = [k for k, r, ok in worst60 if not ok]
print("60-digit closed form: first k whose double is wrong:", first_bad60[:5])

# Compare with the author's table in check/target.py
import target as T
mism = [k for k in range(1, 65) if T.Q_D[k] != nearest_double(arb_to_fraction(Q_arb(k)))
        or T.Q_DD[k] != dd_nearest(arb_to_fraction(Q_arb(k)))]
print("author's Q_D/Q_DD mismatches vs arb:", mism)

# pi^2/4 double-double and its error; the double just below 9 pi^2/4
p4 = arb_to_fraction(PI ** 2 / 4)
hi, lo = dd_nearest(p4)
err = abs(p4 - Fraction(hi) - Fraction(lo))
print("pi^2/4 dd:", hi.hex(), lo.hex(), " |err| = 2^", float(mp.log(mpf(err.numerator) / err.denominator, 2)))
c2 = arb_to_fraction(9 * PI ** 2 / 4)
c2lo = float(c2)
import math
if Fraction(c2lo) > c2:
    c2lo = math.nextafter(c2lo, 0.0)
print("kC2Lo", c2lo.hex(), "below c'_2:", Fraction(c2lo) < c2, "author's:", T.C2LO.hex(), "dd author:", [x.hex() for x in T.PI2_4_DD])
print("author's INVFACT2 for k<=15 correctly rounded:",
      all(T.INVFACT2[k] == float(Fraction(1, math.factorial(k + 2))) for k in range(16)))
