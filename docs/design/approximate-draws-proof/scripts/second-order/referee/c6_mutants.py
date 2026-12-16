# Do the containment checks have teeth? Each mutant of the spec should fail some check.
import math, random
import sys
from mpmath import mp, mpf, mpc
import fp, spec_impl as S
from fp import U, up
import c5_nodes as C5  # runs the clean node suite first (asserts)
from c4_coeffs import W0s, T1, Sn
v = float.fromhex("0x1.91ffp+0"); W0 = -v * v
q = abs(W0) / S.kC2Lo * (1 + 4 * U)
e = math.frexp(q)[1]
print("qhat at v cap", q, "frexp e", e, "M1", (105 + (-e) - 1) // (-e))

def c_fails(mut):
    for W0 in W0s:
        t1 = T1(W0)
        for b in [1.0, 1e6, 1e12, 2.0 ** 899]:
            x = float(b * t1 / 2)
            so = S.SO(W0, x, b)
            cm, cr = so.c
            if mut == 'no2^-94':
                cr = up(U * abs(cm) + 2.0 ** -1000)
            if mut == 'signflip':
                cm = 2 * x + (2 * x - cm)  # 2x + b T1
            if abs(mpf(cm) - (2 * mpf(x) - mpf(b) * t1)) > cr:
                return True
    return False
for m in ['no2^-94', 'signflip']:
    print("c mutant", m, "caught:", c_fails(m))

def sig_fails():
    for W0 in W0s:
        so = S.SO(W0, 1.0, 1.0)
        for n in range(2, 21):
            mid, rad = so.sigma[n]
            # mutant: radius = rest term only (recompute rest from the series: rad minus the (8M+8)u mag part ~ use u|mid| only)
            if abs(mpf(mid) - Sn(W0, n) / n) > U * abs(mid) * 0.5:
                return True
    return False
print("sigma_n radius cut to u|mid|/2 caught:", sig_fails())
